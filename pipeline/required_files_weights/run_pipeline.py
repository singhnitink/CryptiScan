#!/usr/bin/env python3
"""
CryptoBank -> ESM-Scan -> Mutagenesis Pipeline Orchestrator
===========================================================
Stages:
    1.  clean_structure.py  : Fetch the entry from RCSB and split it with
                              MDAnalysis. Keeps BOTH the full protein
                              (<pdb>_protein.pdb, all chains) and one file per
                              ligand under <pdb>_ligands/. Waters are dropped.
    2.  clean_structure.py  : Select the user-requested chain -> <pdb>.pdb.
                              Every later stage operates on this single chain.
    3.  scrape_cryptobank.py / predict_cryptic_local.py
                            : Find the top cryptic pocket residues.
    4.  esm_scanner.py      : Run ESM-Scan (ESM-1v zero-shot variant scoring) on
                              the top cryptic residues to find the best amino acid
                              mutation for each position (highest fitness score).
    5.  openmm_mutate.py    : Build the relaxed 3D mutant structure with PDBFixer +
                              OpenMM.
    5b. clean_structure.py  : Validate the mutant for SAM2 -> sam2_input.pdb.
    6.  manifest.json       : Manifest describing the run, ready for the
                              SAM2 / aSAM ensemble stage.

Usage:
------
    python3 run_pipeline.py --pdb 1JWP --chain A --top 5 \
        --esm_model /opt/models/esm1v_t33_650M_UR90S_1.pt \
        --esm_python /opt/conda/bin/python3 \
        --mode combined \
        --check_numbering
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

VALID_AA3 = {
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
}

# Recorded in the manifest so the report names the method that built the mutant.
# Scripts that accept --device. The orchestrator's default scraper,
# scrape_cryptobank.py, queries a web service and has no such option, so the
# flag cannot be appended unconditionally: doing so made a run with the
# orchestrator's own defaults die at Stage 3.
DEVICE_AWARE = {"predict_cryptic_local.py", "esm_scanner.py"}

MUTATION_ENGINES = {
    "openmm_mutate.py": "PDBFixer + OpenMM",
}


def log(msg):
    print(f"[PIPELINE] {msg}", file=sys.stderr)


# ---------------------------------------------------------------------------
# STAGE 3: cryptic residue prediction (CryptoBank web or local ProtT5)
# ---------------------------------------------------------------------------
def get_cryptic_residues(pdb, chain, top, score_type, workdir, scraper, python_exe,
                         device="auto"):
    """Queries CryptoBank for crypticity scores and returns the whole chain,
    ranked best first. The full ranking is needed because skipped residues are
    replaced by the next ones down."""
    out_json = workdir / f"{pdb}_{chain}_cryptic.json"
    cmd = [python_exe, str(scraper), "--pdb", pdb, "--chain", chain,
           "--top", str(top), "--score_type", score_type, "--output", str(out_json)]
    # Without this the scraper picks its own device and there is no way to
    # override it from the launcher, which is what makes a CPU run impossible.
    if device and device != "auto" and Path(scraper).name in DEVICE_AWARE:
        cmd += ["--device", device]
    log(f"Stage 3: cryptic residues -> {out_json.name}")
    log(f"         scraper python: {python_exe}")
    subprocess.run(cmd, check=True)
    data = json.loads(out_json.read_text())
    residues = data.get("all_residues") or data.get("top_residues", [])
    for rank, r in enumerate(residues, 1):
        r["rank"] = rank
    log(f"         ranked {len(residues)} residues; top {top}: "
        + ", ".join(f"{r['resname_3letter']}{r['resid']}" for r in residues[:top]))
    return residues


# ---------------------------------------------------------------------------
# STAGES 1 & 2: fetch, split protein/ligands, then select the chain
# ---------------------------------------------------------------------------
# A peptide bond is 1.33 A. DSSP calls the chain broken when consecutive
# residues have their C and N more than 2.5 A apart; the same convention is
# used here so the answer matches what a reader would get from DSSP.
CHAIN_BREAK_A = 2.5


def find_chain_breaks(pdb_file, chain):
    """Places where consecutive residues of the chain are not bonded.

    Returns a list of dicts, one per break, in chain order. A break means the
    deposited model is missing residues there. Nothing downstream repairs it:
    the sequence handed to the language models joins the two flanking residues
    as if they were neighbors, and the ensemble generator builds a chain in
    which they are bonded. That may be harmless, but it must not be silent --
    the residue numbers on either side of a break are reported so the reader
    can judge how close it sits to the residues being mutated."""
    residues = []                      # (resseq, icode, resname, {atom: xyz})
    index = {}
    try:
        with open(pdb_file) as fh:
            for line in fh:
                if not line.startswith("ATOM") or len(line) < 54:
                    continue
                if chain and line[21] != chain:
                    continue
                name = line[12:16].strip()
                if name not in ("N", "C"):
                    continue
                key = (int(line[22:26]), line[26].strip())
                if key not in index:
                    index[key] = len(residues)
                    residues.append((key[0], key[1], line[17:20].strip(), {}))
                residues[index[key]][3].setdefault(
                    name, (float(line[30:38]), float(line[38:46]), float(line[46:54])))
    except Exception as e:
        log(f"  WARNING: could not check chain continuity in {pdb_file}: {e}")
        return []

    breaks = []
    for (n1, i1, r1, a1), (n2, i2, r2, a2) in zip(residues, residues[1:]):
        if "C" not in a1 or "N" not in a2:
            continue
        d = sum((x - y) ** 2 for x, y in zip(a1["C"], a2["N"])) ** 0.5
        if d > CHAIN_BREAK_A:
            breaks.append({
                "after": f"{r1}{n1}{i1}", "before": f"{r2}{n2}{i2}",
                "after_resid": n1, "before_resid": n2,
                "c_n_distance_A": round(d, 2),
                "residues_missing_by_numbering": max(n2 - n1 - 1, 0),
            })
    return breaks


def looks_like_a_path(pdb):
    """True if --pdb was plainly meant as a file path, not an accession code."""
    return (os.sep in pdb or "/" in pdb
            or pdb.lower().endswith((".pdb", ".ent", ".cif")))


def pdb_tag_from(pdb):
    """Short identifier used to build every output name.

    --pdb accepts either an accession code or a path to a local file. The raw
    value cannot be used for naming: for a local path it is a whole filesystem
    path, and 'workdir / f"{path}_protein.pdb"' with a leading slash resolves
    to an ABSOLUTE path, so the outputs land outside the job directory
    entirely. Strip to the bare stem."""
    # Test the NAME, not the raw string: '/data/2wgb.pdb/' ends in a slash,
    # and the launcher's basename drops it, so testing the raw value made the
    # two derivations disagree.
    name = Path(pdb).name
    return name[:-4] if name.lower().endswith(".pdb") else name


DEVICE_PROBE = """
import sys
try:
    import torch
    if not torch.cuda.is_available():
        sys.exit(1)
    (torch.zeros(1, device="cuda") + 1).cpu()
except Exception:
    sys.exit(1)
sys.exit(0)
"""


_DEVICE_CACHE = {}


def resolve_device(requested, python_exe):
    """Turn 'auto' into a concrete device for the stage python_exe will run.

    Resolved in the orchestrator rather than left to each sub-script so the
    manifest can record what actually ran. The probe runs in the interpreter
    that will do the work -- the crypticity stage and the ESM-1v stage can be
    given different interpreters, with different torch builds, so each is
    probed in its own and the answers are cached per interpreter. It launches
    a real kernel: torch.cuda.is_available() returns True for a card whose
    compute capability that build ships no kernels for, and the failure then
    surfaces only after the model has loaded.

    An explicit 'cuda' or 'cpu' is taken at face value."""
    if requested and requested != "auto":
        return requested
    key = str(python_exe)
    if key in _DEVICE_CACHE:
        return _DEVICE_CACHE[key]
    device, reason = "cpu", ""
    try:
        r = subprocess.run([python_exe, "-c", DEVICE_PROBE],
                           capture_output=True, text=True, timeout=300)
        if r.returncode == 0:
            device = "cuda"
        else:
            reason = (getattr(r, "stderr", "") or "").strip().splitlines()[-1:] or [""]
            reason = reason[0][:200]
    except Exception as e:
        reason = str(e)[:200]
    if device == "cpu":
        log(f"Device: no usable GPU for {Path(key).name}; running on CPU."
            + (f" ({reason})" if reason else ""))
    _DEVICE_CACHE[key] = device
    return device


def chains_in_pdb(pdb_file):
    """Chain IDs that carry ATOM records in a PDB file, sorted.

    Column 22 (0-indexed 21). Used as the fallback inventory: Stage 1 has two
    paths that return before clean_structure.py writes <tag>_prep.json --
    --no_clean, and reusing an existing <tag>_protein.pdb -- and on those
    paths the structure itself is the only inventory there is.

    Made to answer the same question prep.json does, so that --chain auto does
    not depend on which Stage 1 path ran: ATOM records only (a chain holding
    nothing but ligands or waters is not a candidate), and sorted, as
    clean_structure.py records them."""
    seen = set()
    try:
        with open(pdb_file) as fh:
            for line in fh:
                if line.startswith("ATOM") and len(line) > 21:
                    cid = line[21].strip()
                    if cid:
                        seen.add(cid)
    except Exception as e:
        log(f"  WARNING: could not read chains from {pdb_file}: {e}")
    return sorted(seen)


def resolve_chain(chain, workdir, pdb_tag, protein_pdb=None):
    """Turn --chain auto into a concrete chain ID. Returns the chain, or exits
    with the list of what the structure actually contains.

    A hard-coded default of 'A' is a convention, not a guarantee: an arbitrary
    input file need not contain a chain A, and silently analyzing the wrong
    one is worse than stopping."""
    prep_json = workdir / f"{pdb_tag.lower()}_prep.json"
    available, source = [], prep_json.name
    had_inventory = prep_json.is_file()
    if had_inventory:
        try:
            available = json.loads(prep_json.read_text()).get("chains", []) or []
        except Exception as e:
            log(f"  WARNING: could not read {prep_json.name}: {e}")
            had_inventory = False

    # Stage 1 does not always write prep.json; fall back to the structure --
    # but ONLY when there is no inventory at all. An inventory that exists and
    # lists no chains means the input has blank chain IDs, and the protein
    # file written from it then carries a placeholder ('X') that MDAnalysis
    # substitutes for a blank. Reading that back would resolve --chain auto
    # to a chain the input never had, and pass a multi-chain structure with
    # blank IDs through Stage 2 as if it were one validated chain.
    if not available and not had_inventory and protein_pdb and Path(protein_pdb).is_file():
        available = chains_in_pdb(protein_pdb)
        if available:
            source = Path(protein_pdb).name
            log(f"Stage 2: no chain inventory; read chains from {source}")

    if chain != "auto":
        if available and chain not in available:
            log(f"ERROR: chain '{chain}' is not in this structure. "
                f"Available: {', '.join(available)}")
            sys.exit(1)
        return chain

    if not available:
        if had_inventory:
            log("ERROR: --chain auto, but this structure declares no chain IDs "
                f"at all ({source} lists none, and none appear in the ATOM "
                "records). Assign a chain ID before running, or pass --chain "
                "to name the blank one.")
        else:
            log("ERROR: --chain auto, but no chain inventory could be found "
                f"({source} is absent and no structure was readable). "
                "Re-run with --chain set explicitly.")
        sys.exit(1)

    picked = available[0]
    if len(available) > 1:
        log(f"Stage 2: no chain requested; using chain {picked} "
            f"(available: {', '.join(available)}). Pass --chain explicitly to "
            f"choose a different one.")
    else:
        log(f"Stage 2: no chain requested; using the only chain, {picked}.")
    return picked


def fetch_and_split(pdb, pdb_tag, workdir, do_clean, prep_script, prep_python):
    """STAGE 1. Fetches the entry from RCSB and splits it with MDAnalysis into
    workdir/<tag>_protein.pdb  (all chains, standard residues) and
    workdir/<tag>_ligands/<RES>_<CH><N>.pdb (one file per ligand, any resname).
    Waters are dropped. Returns the all-chain protein file."""
    base = pdb_tag.lower()
    protein = workdir / f"{base}_protein.pdb"
    if protein.exists():
        log(f"Stage 1: using existing {protein.name} (not overwriting)")
        return protein

    raw = workdir / f"{base}_raw.pdb"
    src = Path(pdb)
    if src.is_file():
        shutil.copy(str(src), str(raw))
        log(f"Stage 1: using local structure {src.name} -> {raw.name}")
    elif looks_like_a_path(pdb):
        # Not a file, and not shaped like an accession code either. Without
        # this the value fell through to the download branch, and a mistyped
        # path was reported as an RCSB failure for a URL built from the path.
        log(f"ERROR: structure file not found: {pdb}")
        log("       --pdb takes an accession code (e.g. 2WGB) or the path to "
            "an existing .pdb file.")
        sys.exit(1)
    elif raw.exists():
        log(f"Stage 1: reusing already-downloaded {raw.name}")
    else:
        url = f"https://files.rcsb.org/download/{pdb.upper()}.pdb"
        log(f"Stage 1: fetching {url}")
        try:
            urllib.request.urlretrieve(url, raw)
        except Exception as e:
            log(f"  ERROR downloading PDB: {e}")
            log(f"  Place the file manually at: {raw}")
            sys.exit(1)

    if not do_clean:
        shutil.copy(str(raw), str(protein))
        log(f"Stage 1: skipping cleanup -> {protein.name} (--no_clean)")
        return protein

    log(f"Stage 1: splitting protein/ligands with MDAnalysis")
    subprocess.run([prep_python, str(prep_script),
                    "--mode", "split",
                    "--pdb", str(raw),
                    "--outdir", str(workdir),
                    "--basename", base], check=True)
    if not protein.exists():
        log(f"  ERROR: structure preparation did not produce {protein.name}")
        sys.exit(1)
    return protein


def select_chain(protein_all, chain, pdb_tag, workdir, do_clean, prep_script, prep_python):
    """STAGE 2. Reduces the structure to the single chain the user selected and
    validates it (standard residues only, every residue has a CA). This one
    chain is what CryptoBank, ESM-Scan, mutagenesis and SAM2 all operate on."""
    dest = workdir / f"{pdb_tag.lower()}.pdb"
    if dest.exists():
        log(f"Stage 2: using existing {dest.name} (not overwriting)")
        return dest

    if not do_clean:
        shutil.copy(str(protein_all), str(dest))
        log(f"Stage 2: skipping chain selection -> {dest.name} (--no_clean)")
        return dest

    log(f"Stage 2: selecting chain {chain} -> {dest.name}")
    subprocess.run([prep_python, str(prep_script),
                    "--mode", "extract",
                    "--pdb", str(protein_all),
                    "--chain", chain,
                    "--output", str(dest)], check=True)
    return dest


def validate_for_sam2(mutant_pdb, chain, workdir, prep_script, prep_python):
    """Re-checks the mutant structure against SAM2's requirements before the
    ensemble stage. The structure is already single-chain by this point, so
    this is a validation pass rather than a filter."""
    dest = workdir / "sam2_input.pdb"
    log(f"Stage 5b: validating mutant for SAM2 -> {dest.name}")
    subprocess.run([prep_python, str(prep_script),
                    "--mode", "extract",
                    "--pdb", str(mutant_pdb),
                    "--chain", chain,
                    "--output", str(dest)], check=True)
    return dest


def check_numbering(pdb_file, chain, residues):
    """Verifies that residue IDs from CryptoBank match residues present in the PDB."""
    present = {}
    for line in Path(pdb_file).read_text().splitlines():
        if line.startswith("ATOM") and len(line) > 25 and line[21] == chain:
            try:
                present[int(line[22:26])] = line[17:20].strip()
            except ValueError:
                continue
    mism = []
    for r in residues:
        got = present.get(r["resid"])
        if got is None:
            mism.append(f"  resid {r['resid']} ({r['resname_3letter']}) NOT FOUND in chain {chain}")
        elif got != r["resname_3letter"]:
            mism.append(f"  resid {r['resid']}: CryptoBank={r['resname_3letter']}, PDB={got}")
    if mism:
        log("WARNING: residue-numbering mismatches:")
        for m in mism:
            log(m)
        log("  -> numbering may be offset; resolve before trusting mutations.")
        return False
    log(f"Stage 3: numbering check OK ({len(residues)} residues matched in chain {chain})")
    return True


# ---------------------------------------------------------------------------
# STAGE 4: ESM-Scan mutation scoring (select best mutation per residue)
# ---------------------------------------------------------------------------
def run_esm_scan(pdb_file, chain, residues, workdir, esm_script, esm_model, esm_python,
                 mutation_set="charged_polar", n_mutate=0, device="auto"):
    """
    Uses ESM-Scan to score substitutions at each cryptic position and select the
    highest-scoring one from --mutation_set (charged/polar by default, so the
    mutation actually destabilises the closed state).

    A residue whose wild type is already charged/polar is marked skipped: it is
    scored for the report but not mutated. ESM-Scan walks down the ranking past
    skipped residues until n_mutate residues have a mutation; only the residues
    it reached are returned.
    """
    res_list_str = ",".join(str(r["resid"]) for r in residues)
    out_json = workdir / f"{pdb_file.stem}_esm_results.json"
    out_csv = workdir / f"{pdb_file.stem}_esm_summary.csv"

    cmd = [
        esm_python, str(esm_script),
        "--pdb", str(pdb_file),
        "--chain", chain,
        "--residues", res_list_str,
        "--model_path", str(esm_model),
        "--mutation_set", str(mutation_set),
        "--n_mutate", str(n_mutate),
        "--output_json", str(out_json),
        "--output_csv", str(out_csv)
    ]
    # Same reason as Stage 3: the scanner accepts --device but nothing reached
    # it, so there was no way to run this stage without a GPU.
    if device and device != "auto" and Path(esm_script).name in DEVICE_AWARE:
        cmd += ["--device", device]
    log("Stage 4: Running ESM-Scan (predicting best mutation for each residue)...")
    log(f"         Model: {esm_model}")
    log(f"         Mutation set: {mutation_set}")
    log(f"         Mutations requested: {n_mutate or 'one per residue'}")
    log(f"         ESM Python: {esm_python}")
    subprocess.run(cmd, check=True)

    esm_data = json.loads(out_json.read_text())
    esm_map = {item["resid"]: item for item in esm_data}

    # ESM-Scan stops once it has n_mutate residues, so keep the ranking only
    # down to the last residue it returned.
    reached = [i for i, r in enumerate(residues) if r["resid"] in esm_map]
    residues = residues[:reached[-1] + 1] if reached else []

    # Attach the best mutation to each residue in the list
    for r in residues:
        resid = r["resid"]
        info = esm_map.get(resid)

        if info is None:
            # Never invent a substitution here. This used to default to ALA,
            # which is nonpolar -- the exact opposite of what the restricted
            # set is for -- and it happened silently.
            log(f"WARNING: no ESM score for resid {resid}; it will NOT be mutated.")
            r["target_mut"] = None
            r["esm_score"] = None
            r["skip_mutation"] = True
            r["skip_reason"] = "no ESM score returned for this residue"
            continue

        r["esm_candidates"] = info.get("candidates_ranked", [])
        r["esm_all_candidates"] = info.get("all_candidates_ranked", [])
        r["selection_set"] = info.get("selection_set")

        if info.get("skip_mutation"):
            reason = ("wild type is already in the selection set"
                      if info.get("wt_in_selection_set")
                      else "no candidate available in the selection set")
            log(f"         Residue {r['resname_3letter']}{resid} -> SKIPPED ({reason})")
            r["target_mut"] = None
            r["esm_score"] = None
            r["skip_mutation"] = True
            r["skip_reason"] = reason
            continue

        r["target_mut"] = info["best_mut_aa3"]
        r["esm_score"] = info["best_score"]
        r["skip_mutation"] = False
        log(f"         Residue {r['resname_3letter']}{resid} -> Best ESM mutation: "
            f"{r['target_mut']} (score: {r['esm_score']:+.4f})")

    return residues


# ---------------------------------------------------------------------------
# STAGE 5: mutagenesis
# ---------------------------------------------------------------------------
def run_mutate(mutate_script, base, respos, restyp, chain, workdir, mutate_python,
               threads=1):
    """Executes the mutagenesis script (openmm_mutate.py, or a replacement
    taking the same positional arguments) to introduce one mutation and relax
    its side chain.

    threads is forwarded to openmm_mutate.py only: one thread is what makes its
    output reproducible, and a replacement script need not have the option."""
    cmd = [mutate_python, str(mutate_script), base, str(respos), restyp, chain]
    if Path(mutate_script).name == "openmm_mutate.py":
        cmd += ["--threads", str(threads)]
    logf = workdir / f"mutate_{restyp}{respos}.log"
    log(f"  mutate {chain}/{respos} -> {restyp}   (log: {logf.name})")
    with open(logf, "w") as lf:
        subprocess.run(cmd, cwd=str(workdir), check=True, stdout=lf, stderr=subprocess.STDOUT)
    out = workdir / f"{base}{restyp}{respos}.pdb"
    if not out.exists():
        raise FileNotFoundError(f"{Path(mutate_script).name} did not produce {out} (see {logf})")
    return out


def mutate_independent(mutate_script, pdb_base, residues, chain, workdir, mutate_python,
                       threads=1):
    """Builds N separate single-point mutant structures."""
    mutants = []
    for r in residues:
        respos, wt, target_mut = r["resid"], r["resname_3letter"], r["target_mut"]
        out = run_mutate(mutate_script, pdb_base, respos, target_mut, chain,
                         workdir, mutate_python, threads=threads)
        canonical = workdir / f"{pdb_base}_{wt}{respos}{target_mut}.pdb"
        shutil.move(str(out), str(canonical))
        mutants.append({
            "residue": f"{wt}{respos}",
            "resid": respos,
            "wt": wt,
            "mut": target_mut,
            "chain": chain,
            "pdb_file": canonical.name,
            "crypticity_score": r.get("score"),
            "esm_score": r.get("esm_score")
        })
    return mutants


def mutate_combined(mutate_script, pdb_base, residues, chain, workdir, mutate_python, n, suffix="esm",
                    threads=1):
    """Applies ALL mutations sequentially into ONE combined structure."""
    current_base = pdb_base
    applied = []
    for i, r in enumerate(residues, 1):
        respos, wt, target_mut = r["resid"], r["resname_3letter"], r["target_mut"]
        out = run_mutate(mutate_script, current_base, respos, target_mut, chain,
                         workdir, mutate_python, threads=threads)
        rolling = workdir / f"{pdb_base}_step{i}.pdb"
        shutil.move(str(out), str(rolling))
        current_base = rolling.stem
        applied.append({
            "residue": f"{wt}{respos}",
            "resid": respos,
            "wt": wt,
            "mut": target_mut,
            "esm_score": r.get("esm_score")
        })

    final = workdir / f"{pdb_base}_top{n}_{suffix}_mutant.pdb"
    shutil.move(str(workdir / f"{current_base}.pdb"), str(final))

    # Clean intermediate step files
    for i in range(1, len(applied)):
        p = workdir / f"{pdb_base}_step{i}.pdb"
        if p.exists():
            p.unlink()

    log(f"         combined mutant with {len(applied)} mutations -> {final.name}")
    return [{
        "residue": "combined",
        "chain": chain,
        "mutations": applied,
        "pdb_file": final.name
    }]


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(
        description="CryptoBank -> ESM-Scan -> mutagenesis pipeline orchestrator",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pdb", required=True,
                   help="Target PDB accession code (e.g. 2WGB), or a path to a "
                        "local .pdb file")
    p.add_argument("--chain", default="auto",
                   help="Target chain ID, or 'auto' (default) to take the first "
                        "chain present in the structure. There is no guarantee "
                        "that a given entry has a chain A, so 'auto' reports "
                        "which chain it picked and what the alternatives were.")
    p.add_argument("--device", default="auto", choices=["auto", "cuda", "cpu"],
                   help="Compute device for the two model stages (crypticity "
                        "and ESM-1v). 'auto' uses the GPU only if it can "
                        "actually execute a kernel, and falls back to CPU "
                        "otherwise; torch.cuda.is_available() alone is not a "
                        "sufficient test, because a card whose architecture "
                        "this torch build has no kernels for still enumerates.")
    p.add_argument("--top", type=int, default=5,
                   help="Number of cryptic residues to mutate. With the esm strategy, "
                        "residues that are skipped are replaced by the next ones down "
                        "the crypticity ranking, so this many are mutated.")
    p.add_argument("--score_type", choices=["raw", "normalized"], default="raw")
    
    # Mutation strategy: ESM-Scan (default) or manual fixed amino acid
    p.add_argument("--strategy", choices=["esm", "manual"], default="esm",
                   help="Mutation strategy: 'esm' (scores and picks best mutation via ESM-1v) "
                        "or 'manual' (mutates all residues to --mutate_to)")
    p.add_argument("--mutate_to", default="GLU",
                   help="Target residue type (3-letter) if strategy is 'manual'.")
    p.add_argument("--mutation_set", default="charged_polar",
                   help="Which amino acids ESM-Scan may choose from: charged, polar, "
                        "charged_polar (default), all, or a custom comma list. "
                        "Charged/polar substitutions destabilise the closed state so "
                        "the cryptic pocket can open; 'all' restores the unrestricted "
                        "19-way scan, which tends to pick conservative nonpolar swaps.")
    
    p.add_argument("--mode", choices=["independent", "combined"], default="combined",
                   help="combined = ONE file with all mutations (default); "
                        "independent = N separate mutants")
    p.add_argument("--no_clean", action="store_true",
                   help="Feed the raw downloaded PDB to mutagenesis (skip auto-cleaning)")
    p.add_argument("--workdir", default="pipeline_out")
    
    # Scripts & Models
    p.add_argument("--scraper", default="scrape_cryptobank.py")
    p.add_argument("--esm_script", default="esm_scanner.py")
    p.add_argument("--mutate_script", default="openmm_mutate.py",
                   help="Mutagenesis script (default: openmm_mutate.py)")
    p.add_argument("--prep_script", default="clean_structure.py",
                   help="MDAnalysis structure-preparation script")
    p.add_argument("--esm_model",
                   default=os.environ.get("ESM_MODEL", "/opt/models/esm1v_t33_650M_UR90S_1.pt"),
                   help="Path to pre-trained ESM-1v model checkpoint")
    
    # Python Environments
    p.add_argument("--scraper_python", default=sys.executable,
                   help="Python interpreter for CryptoBank scraper")
    p.add_argument("--esm_python",
                   default="/opt/conda/bin/python3",
                   help="Python interpreter with torch & esm")
    p.add_argument("--mutate_python",
                   default="/opt/conda/envs/mutate/bin/python3",
                   help="Python interpreter for --mutate_script (PDBFixer + OpenMM env)")
    p.add_argument("--prep_python", default="/opt/conda/envs/prep/bin/python3",
                   help="Python interpreter with MDAnalysis (separate conda env)")
    
    p.add_argument("--mutate_threads", type=int, default=1,
                   help="CPU threads for the OpenMM mutagenesis stage (default 1). "
                        "One thread is the only setting that reproduces: with "
                        "more, two runs with identical inputs give side chains "
                        "several angstroms apart. It is also slow, roughly ten "
                        "minutes per mutation; raise this only if you do not "
                        "need to reproduce the mutant structure exactly.")
    p.add_argument("--check_numbering", action="store_true")
    p.add_argument("--skip_mutate", action="store_true")
    args = p.parse_args()
    if args.mutate_threads < 1:
        p.error("--mutate_threads must be >= 1")

    # Resolve paths
    scraper_path = Path(args.scraper).resolve()
    esm_script_path = Path(args.esm_script).resolve()
    mutate_path = Path(args.mutate_script).resolve()
    engine = MUTATION_ENGINES.get(mutate_path.name, mutate_path.name)
    prep_path = Path(args.prep_script).resolve()
    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    # --pdb may be an accession code or a local file path. Everything from here
    # on names its outputs from the tag, never from the raw value.
    pdb_tag = pdb_tag_from(args.pdb)

    # Resolve the device up front so the manifest records what actually ran,
    # rather than the word "auto". Each model stage is probed in the
    # interpreter that will run it; inside the container they are the same.
    device_esm = resolve_device(args.device, args.esm_python)
    args.device = resolve_device(args.device, args.scraper_python)

    # Stage 1: fetch from RCSB and split protein / ligands
    protein_all = fetch_and_split(args.pdb, pdb_tag, workdir,
                                  do_clean=not args.no_clean,
                                  prep_script=prep_path,
                                  prep_python=args.prep_python)

    # Resolve --chain auto now that Stage 1 has written the chain inventory.
    # Done before Stage 2 so that every later stage, and the manifest, record
    # a concrete chain ID rather than the word "auto".
    args.chain = resolve_chain(args.chain, workdir, pdb_tag,
                               protein_pdb=protein_all)

    # Stage 2: chain selection. Everything downstream -- CryptoBank, ESM-Scan,
    # mutagenesis and SAM2 -- works on this single chain.
    pdb_file = select_chain(protein_all, args.chain, pdb_tag, workdir,
                            do_clean=not args.no_clean,
                            prep_script=prep_path,
                            prep_python=args.prep_python)
    pdb_base = pdb_file.stem

    # Chain continuity. Reported, never repaired: see find_chain_breaks().
    chain_breaks = find_chain_breaks(pdb_file, args.chain)
    if chain_breaks:
        log(f"WARNING: chain {args.chain} has {len(chain_breaks)} break(s) in "
            f"the deposited model:")
        for b in chain_breaks:
            log(f"WARNING:   between {b['after']} and {b['before']}: C-N "
                f"distance {b['c_n_distance_A']} A, "
                f"{b['residues_missing_by_numbering']} residue(s) missing by "
                f"numbering")
        log("WARNING: the missing residues are NOT modelled. The sequence "
            "scored by the language models joins the flanking residues as "
            "neighbors, and the ensemble generator builds them bonded. "
            "Recorded in the manifest as 'chain_breaks'.")
    else:
        log(f"Stage 2: chain {args.chain} is continuous (no C-N distance over "
            f"{CHAIN_BREAK_A} A)")

    # Stage 3: CryptoBank / local ProtT5 on the selected chain
    ranked = get_cryptic_residues(pdb_tag, args.chain, args.top, args.score_type,
                                  workdir, scraper_path, args.scraper_python,
                                  device=args.device)
    if not ranked:
        log("No cryptic residues returned; stopping.")
        sys.exit(1)

    # Stage 4: Decide mutations (ESM-Scan or Manual)
    if args.strategy == "esm":
        if not os.path.exists(args.esm_model):
            log(f"WARNING: ESM model not found at {args.esm_model}. Falling back to manual '{args.mutate_to}'")
            residues = ranked[:args.top]
            for r in residues:
                r["target_mut"] = args.mutate_to.upper()
                r["esm_score"] = None
            suffix = args.mutate_to.lower()
        else:
            residues = run_esm_scan(pdb_file, args.chain, ranked, workdir,
                                    esm_script_path, args.esm_model, args.esm_python,
                                    mutation_set=args.mutation_set, n_mutate=args.top,
                                    device=device_esm)
            suffix = "esm"
    else:
        mutate_to = args.mutate_to.upper()
        if mutate_to not in VALID_AA3:
            log(f"ERROR: --mutate_to '{mutate_to}' is not a valid amino acid.")
            sys.exit(1)
        residues = ranked[:args.top]
        for r in residues:
            r["target_mut"] = mutate_to
            r["esm_score"] = None
        suffix = mutate_to.lower()

    if args.check_numbering:
        check_numbering(pdb_file, args.chain, residues)

    # Residues whose wild type is already charged/polar are scored but not
    # mutated -- swapping one polar residue for another will not open a pocket.
    to_mutate = [r for r in residues if r.get("target_mut")]
    n_skipped = len(residues) - len(to_mutate)
    if n_skipped:
        log(f"Stage 4: {len(to_mutate)} of {len(residues)} residues will be mutated "
            f"(ranks 1-{len(residues)}); {n_skipped} skipped:")
        for r in residues:
            if not r.get("target_mut"):
                log(f"         {r['resname_3letter']}{r['resid']} -- "
                    f"{r.get('skip_reason', 'no mutation selected')}")
    if not to_mutate:
        log("ERROR: every ranked residue was skipped, so there is nothing to mutate.")
        log("       All of them are already in the mutation set. Consider a different "
            "--mutation_set.")
        sys.exit(1)
    if len(to_mutate) < args.top:
        log(f"WARNING: {args.top} mutations requested but only {len(to_mutate)} residues "
            f"in chain {args.chain} can be mutated.")

    # Stage 5: mutagenesis
    mutants = []
    if not args.skip_mutate:
        log(f"Stage 5: {engine} ({args.mode} mode)")
        if args.mode == "combined":
            mutants = mutate_combined(mutate_path, pdb_base, to_mutate,
                                      args.chain, workdir, args.mutate_python,
                                      len(to_mutate), suffix=suffix,
                                      threads=args.mutate_threads)
        else:
            mutants = mutate_independent(mutate_path, pdb_base, to_mutate,
                                         args.chain, workdir, args.mutate_python,
                                         threads=args.mutate_threads)
    else:
        log("Stage 5: skipped (--skip_mutate)")

    # Stage 5b: validate the mutant before the ensemble stage.
    # In "combined" mode there is one entry; in "independent" mode the last
    # mutant is used, matching the launcher's previous "first *_mutant.pdb" pick.
    sam2_input = None
    if mutants:
        final_mutant = workdir / mutants[-1]["pdb_file"]
        if final_mutant.exists():
            sam2_input = validate_for_sam2(final_mutant, args.chain, workdir,
                                            prep_path, args.prep_python)
        else:
            log(f"Stage 5b: mutant {final_mutant.name} not found, skipping SAM2 prep")

    # Write final manifest
    manifest = {
        "pdb": pdb_tag,
        "pdb_input": args.pdb,          # the raw --pdb value: a code, or a path
        "chain": args.chain,            # always concrete, never "auto"
        "device": args.device,          # crypticity stage; concrete, never "auto"
        "device_esm": device_esm,       # ESM-1v stage
        "mutate_threads": args.mutate_threads,
        "chain_breaks": chain_breaks,   # [] when the chain is continuous
        "mode": args.mode,
        "mutation_engine": engine,
        "strategy": args.strategy,
        "mutation_set": args.mutation_set if args.strategy == "esm" else None,
        "score_type": args.score_type,
        "cleaned": not args.no_clean,
        "protein_all_chains": protein_all.name,
        "source_structure": pdb_file.name,
        "n_mutations_requested": args.top,
        "n_residues_ranked": len(ranked),
        "n_residues_scored": len(residues),
        "n_residues_mutated": len(to_mutate),
        "n_residues_skipped": n_skipped,
        # Every scored residue is kept, skipped ones included, so the report can
        # show their charged/polar scores.
        "cryptic_residues": residues,
        "mutants": mutants,
        "sam2_input": sam2_input.name if sam2_input else None,
        "next_stage": "ensemble generation (aSAM)",
    }
    manifest_path = workdir / f"{pdb_tag}_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2))
    log(f"Wrote manifest -> {manifest_path}")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
