#!/usr/bin/env python3
"""
Builds the human-readable run report for a CryptiScan job.

Reads the structured outputs the pipeline already writes -- <PDB>_manifest.json,
<PDB>_<chain>_cryptic.json, <pdb>_esm_results.json and <pdb>_prep.json -- rather
than scraping stderr, so nothing depends on log formatting.

Writes <jobname>_report.txt plus the wild-type and mutant sequences as FASTA.

Deliberately dependency-free (standard library only) so it runs in either conda
env, or on the host. mdtraj is used only if present, to count ensemble frames.

Usage:
    python3 make_report.py --workdir <run dir> [--jobname NAME] [--container FILE]
                           [--engine asam|bioemu2]

--engine names the program that generated the ensembles. The default, asam,
writes exactly what this script has always written. bioemu2 changes the
wording that would otherwise credit aSAM, and adds what only a BioEmu2 run
has: how many frames were generated and how many kept, which alignment was
used, and how close each ensemble comes to the input structure.
"""

import argparse
import datetime as _dt
import json
import re
import sys
from pathlib import Path

THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}
THREE_OF = {v: k for k, v in THREE_TO_ONE.items()}

SKIP_LABELS = {
    "wild type is already in the selection set": "skipped, wt already charged/polar",
    "no candidate available in the selection set": "skipped, no candidate in set",
    "no ESM score returned for this residue": "skipped, no ESM score",
}

W = 80
def rule(c="-"):
    return c * W

def head(title):
    return f"{rule()}\n {title}\n{rule()}"


# Wording that depends on which program generated the ensembles. Everything
# under "asam" is the text this report has always carried.
ENGINES = {
    "asam": {
        "name": "aSAM",
        "heading": "6. ENSEMBLE GENERATION (aSAM / SAM2)",
        "numbering_note": [
            " NOTE: SAM2 renumbers residues from 0 and drops the C-terminal OXT",
            "       atom, so load the trajectory and the cluster representatives",
            "       with ensemble_output.top.pdb as the topology, not the input PDB.",
        ],
        "no_ensemble": " No ensemble found (SAM2 stage did not run or produced no output).",
        "cryptic_label": " Cryptic residues (aSAM numbering) : ",
        "numbers_are": " Residue numbers in the ensembles are aSAM's (renumbered consecutively);",
    },
    "bioemu2": {
        "name": "BioEmu2",
        "heading": "6. ENSEMBLE GENERATION (BioEmu2)",
        "numbering_note": [
            " NOTE: the ensemble files use the numbering aSAM writes (chain A, residues",
            "       counted from 0), so load the trajectory and the cluster",
            "       representatives with ensemble_output.top.pdb as the topology, not",
            "       the input PDB. BioEmu2's own output, numbered from 1 and holding",
            "       every generated frame, is in ensemble_output_bioemu2/.",
        ],
        "no_ensemble": " No ensemble found (the BioEmu2 stage did not run or produced no output).",
        "cryptic_label": " Cryptic residues (0-based number) : ",
        "numbers_are": " Residue numbers in the ensembles count from 0 along the chain;",
    },
}


def read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except Exception:
        return None


def chain_sequence(pdb_path, chain=None):
    """(sequence, [resid...]) from CA atoms, in file order. Pure text parsing."""
    seq, ids = [], []
    try:
        lines = Path(pdb_path).read_text().splitlines()
    except Exception:
        return "", []
    for line in lines:
        if not line.startswith("ATOM") or len(line) < 27:
            continue
        if line[12:16].strip() != "CA":
            continue
        if chain and line[21] != chain:
            continue
        resname = line[17:20].strip()
        seq.append(THREE_TO_ONE.get(resname, "X"))
        try:
            ids.append(int(line[22:26]))
        except ValueError:
            ids.append(None)
    return "".join(seq), ids


def wrap_fasta(seq, width=60):
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))


def ensemble_frames(workdir):
    dcd = workdir / "ensemble_output.traj.dcd"
    top = workdir / "ensemble_output.top.pdb"
    if not dcd.exists():
        return None
    try:
        import mdtraj
        return mdtraj.load(str(dcd), top=str(top)).n_frames
    except Exception:
        # DCD header: frame count is a 4-byte int at offset 8
        try:
            import struct
            with open(dcd, "rb") as fp:
                fp.seek(8)
                return struct.unpack("<i", fp.read(4))[0]
        except Exception:
            return None


def cluster_meta(workdir):
    # asam_cluster_analysis.py writes KEY=VALUE lines meant to be sourced by bash
    path = workdir / "ensemble_clusters" / "cluster_meta.sh"
    if not path.exists():
        return None
    meta = {}
    for line in path.read_text().splitlines():
        key, _, value = line.partition("=")
        meta[key.strip()] = value.strip()
    return meta


def read_settings(path):
    """KEY=VALUE lines of the launcher's run_settings.txt, or {} if absent."""
    out = {}
    try:
        for line in Path(path).read_text().splitlines():
            if "=" in line and not line.startswith("#"):
                k, v = line.split("=", 1)
                out[k.strip()] = v.strip()
    except OSError:
        pass
    return out


# What each output file is, and which ones are meant to be used downstream.
# Matched against the path relative to the job directory; first match wins.
FILE_NOTES = [
    (r"^run_settings\.txt$",            "settings this run used (seed, frames, device, chain)"),
    (r"^input/alignment\.a3m$",          "the alignment file exactly as given (MSA=...)"),
    (r"^input/",                         "the local structure file exactly as given"),
    (r"_raw\.pdb$",                      "the entry as downloaded or given, untouched"),
    (r"_protein\.pdb$",                  "all chains, standard residues only, waters removed"),
    (r"_ligands/",                       "one file per ligand/co-solvent taken out of the entry"),
    (r"_prep\.json$",                    "what curation found: chains, residues, ligands"),
    (r"_cryptic\.json$",                 "per-residue crypticity score for the whole chain, ranked"),
    (r"_esm_results\.json$",             "ESM-1v scores for every candidate substitution"),
    (r"_esm_summary\.csv$",              "the same, one row per position, with the chosen residue"),
    (r"_manifest\.json$",                "machine-readable record of the run: residues mutated, "
                                         "chain, device, chain breaks"),
    (r"^mutate_.*\.log$",                "log of one side-chain build (energies, atoms moved)"),
    (r"_step\d+\.pdb$",                  "intermediate structure after that many mutations"),
    (r"_mutant\.pdb$",                   "FINAL MUTANT STRUCTURE (author numbering, heavy atoms)"),
    (r"^sam2_input\.pdb$",               "the mutant, validated, as handed to {engine}"),
    (r"^protein\.pdb$",                  "copy of sam2_input.pdb (the name {engine} is run on)"),
    (r"^wt_start\.pdb$",                 "wt_input.pdb with its missing side chains rebuilt and "
                                         "relaxed as stage 6 does: what BioEmu2 starts the "
                                         "wild-type ensemble from"),
    (r"^wt_input\.pdb$",                 "the wild-type chain, as handed to {engine}"),
    (r"^ensemble_output\.top\.pdb$",     "MUTANT ENSEMBLE topology: load this with the .dcd"),
    (r"^ensemble_output\.traj\.dcd$",    "MUTANT ENSEMBLE, all frames"),
    (r"^wt_ensemble\.top\.pdb$",         "wild-type ensemble topology: load this with the .dcd"),
    (r"^wt_ensemble\.traj\.dcd$",        "wild-type reference ensemble, all frames"),
    (r"_bioemu2/samples\.xtc$",          "BioEmu2's own output: EVERY generated frame, unfiltered"),
    (r"_bioemu2/topology\.cif$",         "topology for samples.xtc (residues numbered from 1)"),
    (r"_bioemu2/physicality\.json$",     "BioEmu2's geometry check, one entry per generated frame"),
    (r"_bioemu2/sampling\.json$",        "what was run: seed, batch, alignment, frames kept, fold check"),
    (r"_bioemu2/alignment\.a3m$",        "the alignment BioEmu2 was given for this ensemble"),
    (r"_bioemu2/system\.yaml$",          "the BioEmu2 system: sequence and declared disulfides"),
    (r"cluster_representatives\.dcd$",   "REPRESENTATIVE CONFORMATIONS for ensemble docking"),
    (r"cluster_representatives\.json$",  "which frame represents each cluster, and its population"),
    (r"^ensemble_clusters/",             "clustering output (PCA projection, assignments)"),
    (r"pocket_analysis/mutant_pocket\.csv$",     "per-frame pocket and fold metrics, mutant"),
    (r"pocket_analysis/wildtype_pocket\.csv$",   "per-frame pocket and fold metrics, wild type"),
    (r"pocket_analysis/.*_rmsf\.csv$",           "per-residue flexibility (RMSF)"),
    (r"pocket_analysis/.*_persistence\.csv$",    "how often each residue lines the pocket"),
    (r"pocket_analysis/pocket_summary\.json$",   "ensemble averages and mutant-vs-wild-type statistics"),
    (r"pocket_analysis/pocket_report\.txt$",     "the same, as readable text"),
    (r"pocket_analysis/frames/",                 "one frame and its fpocket output (kept on request)"),
    (r"^figures/stats_summary\.",       "the statistics table behind the figures"),
    (r"^figures/",                       "figure"),
    (r"pocket_analysis/.*\.png$",        "quick-look plot of the pocket volumes"),
    (r"\.fasta$",                        "sequence of the chain"),
    (r"_local_report\.txt$|_report\.txt$", "this report"),
    # Last: any other structure at the top level is the Stage 2 output.
    (r"^[^/]+\.pdb$",                    "THE SELECTED CHAIN, curated: the wild-type structure "
                                         "every stage works from"),
]


def note_for(relpath, engine_name="aSAM"):
    for pattern, note in FILE_NOTES:
        if re.search(pattern, relpath):
            return note.replace("{engine}", engine_name)
    return ""


def fold_check_failed(record):
    """True if the driver recorded that no kept frame is near the input."""
    return bool(record) and (record.get("rmsd_to_input_A") or {}).get("passed") is False


def bioemu2_block(out, title, record, reference):
    """What one BioEmu2 ensemble was, from the sampling.json the driver wrote.
    `reference` is True for the wild type: a wild-type ensemble that is not
    the input fold invalidates the comparison, whereas a mutant that left it
    may be the result the mutations were chosen to produce."""
    if not record:
        out.append(f" {title:<17}: no sampling record (the ensemble was not produced)")
        return
    generated, kept = record.get("frames_generated", "?"), record.get("frames_kept", "?")
    out.append(f" {title}")
    if record.get("start") == "structure":
        out.append(f"   started from            : the structure in {record.get('input_pdb', '?')}, "
                   f"time lag {record.get('lag_ns', '?'):g} ns"
                   if isinstance(record.get("lag_ns"), (int, float)) else
                   f"   started from            : the structure in {record.get('input_pdb', '?')}")
        for gap in record.get("chain_breaks_in_input") or []:
            # Two numberings meet here, so both are printed: the residue as the
            # input file names it, and its position in the ensemble files.
            out.append(f"   chain break closed      : after {gap.get('after_residue_in_input', '?')} "
                       f"of the input (position {gap.get('after_position', '?')} in the "
                       f"ensemble files)")
            out.append(f"                             C-N {gap.get('c_n_distance_A', '?')} A apart "
                       f"in the starting structure")
        overlaps = record.get("steric_overlaps_in_start")
        if overlaps:
            if overlaps.get("pairs"):
                out.append(f"   steric overlaps in start: {overlaps['pairs']} pair(s) of heavy atoms of "
                           f"different residues closer than {overlaps.get('cutoff_A', '?')} A")
                out.append(f"                             closest {overlaps.get('closest_A', '?')} A "
                           f"({overlaps.get('closest', '?')})")
                out.append("                             WARNING: the structure is strained there, "
                           "and every frame starts from it")
            else:
                out.append(f"   steric overlaps in start: none (no heavy atoms of different residues "
                           f"closer than {overlaps.get('cutoff_A', '?')} A)")
    else:
        out.append("   started from            : the sequence alone (coordinates not used)")
    line = f"   frames generated / kept : {generated} / {kept}"
    if record.get("physicality_checked"):
        line += f"   (physicality check: {record.get('physicality_mode', '?')})"
    else:
        line += "   (physicality NOT checked: every frame kept)"
    out.append(line)
    if record.get("rejection_reasons"):
        reasons = ", ".join(f"{k}: {v}" for k, v in sorted(record["rejection_reasons"].items()))
        out.append(f"   rejected for            : {reasons}")
    msa = record.get("alignment") or {}
    if msa.get("mode") == "single":
        out.append("   alignment               : single sequence (no homologs)")
    elif msa:
        changed = msa.get("query_substitutions") or []
        out.append(f"   alignment               : {msa.get('file', '?')}, depth {msa.get('depth', '?')}"
                   + (f", query row changed at {len(changed)} position(s)" if changed else ""))
    out.append(f"   seed / batch / steps    : {record.get('seed', '?')} / "
               f"{record.get('batch_size', '?')} / {record.get('num_steps', '?')}")
    if record.get("disulfides"):
        pairs = ", ".join("-".join(f"CYS{n}" for n in d.get("input_residue_numbers", []))
                          for d in record["disulfides"])
        out.append(f"   disulfides declared     : {pairs}")
    fold = record.get("rmsd_to_input_A")
    if fold:
        out.append(f"   CA RMSD to the input    : closest frame {fold.get('min', '?')} A, "
                   f"median {fold.get('median', '?')} A, farthest {fold.get('max', '?')} A")
        if fold.get("passed") is False and reference:
            out.append(f"   *** NO FRAME IS WITHIN {fold.get('threshold', '?')} A OF THE INPUT STRUCTURE. ***")
            out.append("   *** The reference ensemble does not contain the input fold, so the   ***")
            out.append("   *** comparison in section 7 does not describe this protein.          ***")
        elif fold.get("passed") is False:
            out.append(f"   NOTE: no frame is within {fold.get('threshold', '?')} A of the input structure. Either the")
            out.append("         mutations displaced the fold, or the model did not fold this sequence")
            out.append("         at all. The wild-type ensemble decides which: if it fails the same")
            out.append("         check, neither ensemble is this protein.")


def build(workdir, jobname, container, ensemble_engine="asam"):
    workdir = Path(workdir)
    out = []
    words = ENGINES[ensemble_engine]

    manifest_files = sorted(workdir.glob("*_manifest.json"))
    manifest = read_json(manifest_files[0]) if manifest_files else {}
    if not manifest:
        print(f"ERROR: no *_manifest.json in {workdir}", file=sys.stderr)
        sys.exit(1)

    pdb_id = manifest.get("pdb", "?")
    chain = manifest.get("chain", "?")
    base = pdb_id.lower()

    cryptic = read_json(workdir / f"{pdb_id}_{chain}_cryptic.json") or {}
    esm = read_json(workdir / f"{base}_esm_results.json") or []
    prep = read_json(workdir / f"{base}_prep.json") or {}

    # timestamp from the <jobname>_<YYYYmmdd>_<HHMMSS> directory name
    stamp = "unknown"
    m = re.search(r"_(\d{8})_(\d{6})$", workdir.name)
    if m:
        try:
            stamp = _dt.datetime.strptime(m.group(1) + m.group(2),
                                          "%Y%m%d%H%M%S").strftime("%Y-%m-%d %H:%M:%S")
        except ValueError:
            pass
    if not jobname:
        jobname = re.sub(r"_\d{8}_\d{6}$", "", workdir.name)

    engine = cryptic.get("source", "unknown")
    mode_label = "local (ProtT5, offline)" if "Local" in engine else \
                 "web (CryptoBank HF Space)" if "hf.space" in engine else "unknown"

    # ---------------------------------------------------------------- header
    out.append(rule("="))
    out.append(" CryptiScan - Run Report")
    out.append(rule("="))
    out.append(f" Job name       : {jobname}")
    out.append(f" Run directory  : {workdir.name}")
    out.append(f" Run started    : {stamp}")
    out.append(f" Report written : {_dt.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    out.append(f" Pipeline       : {mode_label}")
    if ensemble_engine != "asam":
        out.append(f" Ensembles      : {words['name']}")
    if container:
        out.append(f" Container      : {container}")
    out.append("")

    # ------------------------------------------------------------ run settings
    settings = read_settings(workdir / "run_settings.txt")
    if settings:
        out.append(head("0. RUN SETTINGS"))
        out.append(" Everything needed to repeat this run. DEVICE and CHAIN are the")
        out.append(" values that actually ran, after the GPU probe and chain selection.")
        out.append("")
        for key in ("PDB_GIVEN", "CHAIN", "DEVICE", "ENSEMBLE_ENGINE", "BIOEMU_START", "LAG_NS",
                    "SEED", "FRAMES",
                    "TEMPERATURE", "BATCH", "MSA_GIVEN", "PHYSICALITY_FILTER", "FOLD_CHECK_MAX",
                    "TOP", "MODE", "STRATEGY", "MUTATION_SET", "MUTATE_THREADS",
                    "N_CLUSTERS", "PCA_DIM", "POCKET_MIN_EXPLICIT", "POCKET_MIN_OVERLAP",
                    "POCKET_MAX_DIST", "POCKET_SPECIFICITY", "CONTAINER", "FROM_ENVIRONMENT"):
            if key in settings:
                out.append(f"   {key:<20} = {settings[key]}")
        out.append("")

    # ------------------------------------------------------- target structure
    out.append(head("1. TARGET STRUCTURE"))
    out.append(f" PDB ID                : {pdb_id}")
    out.append(f" Selected chain        : {chain}")
    given = str(manifest.get("pdb_input") or pdb_id)
    if "/" in given or given.lower().endswith(".pdb"):
        out.append(f" Source                : local file ({Path(given).name})")
    else:
        out.append(f" Source                : https://files.rcsb.org/download/{pdb_id.upper()}.pdb")
    breaks = manifest.get("chain_breaks")
    if breaks:
        out.append(f" Chain breaks          : {len(breaks)}  (missing residues are NOT modelled)")
        for b in breaks:
            out.append(f"     between {b.get('after')} and {b.get('before')}: "
                       f"C-N {b.get('c_n_distance_A')} A, "
                       f"{b.get('residues_missing_by_numbering')} residue(s) missing by numbering")
    elif breaks is not None:
        out.append(" Chain breaks          : none")
    if prep:
        out.append(f" Chains in entry       : {', '.join(prep.get('chains', [])) or 'n/a'}")
        out.append(f" Protein residues      : {prep.get('n_protein_residues', '?')} (all chains)")
        out.append(f" Waters dropped        : {prep.get('n_waters_dropped', '?')}")
    wt_seq, wt_ids = chain_sequence(workdir / manifest.get("source_structure", f"{base}.pdb"), chain)
    out.append(f" Selected chain length : {len(wt_seq)} residues")
    out.append(f" Cleaned               : {manifest.get('cleaned')}")
    out.append("")
    ligs = prep.get("ligands", []) if prep else []
    out.append(f" Ligands extracted     : {len(ligs)}")
    for lg in ligs:
        out.append(f"     {lg['resname']:<4} chain {lg.get('chain') or '?':<2} "
                   f"resid {lg['resid']:<5} {lg['n_atoms']:>3} atoms  -> {lg['file']}")
    out.append("")

    # ---------------------------------------------------- cryptic prediction
    out.append(head("2. CRYPTIC POCKET PREDICTION"))
    out.append(f" Engine       : {engine}")
    out.append(f" Score type   : {manifest.get('score_type', '?')}")
    # The residues the run examined, in rank order: the requested number of
    # mutable residues plus any skipped on the way down the ranking.
    examined = manifest.get("cryptic_residues") or cryptic.get("top_residues", [])
    n_req = manifest.get("n_mutations_requested")
    n_ranked = manifest.get("n_residues_ranked") or cryptic.get("n_total_residues", "?")
    out.append(f" Residues     : ranks 1-{len(examined)} of {n_ranked} examined")
    if n_req is not None:
        out.append(f" Mutations    : {n_req} requested")
    out.append("")
    out.append("   Rank  Residue      Crypticity  Status")
    out.append("   ----  -----------  ----------  ------------------------------")
    for i, r in enumerate(examined, 1):
        res = f"{r['resname_3letter']}{r['resid']}"
        sc = r.get("score")
        sc_txt = f"{sc:.4f}" if isinstance(sc, (int, float)) else str(sc)
        if r.get("target_mut"):
            status = f"mutate -> {r['target_mut']}"
        elif "target_mut" in r:
            status = SKIP_LABELS.get(r.get("skip_reason"), "skipped")
        else:
            status = ""
        out.append(f"   {r.get('rank', i):>4}  {res:<11}  {sc_txt:<10}  {status}")
    if any(r.get("skip_mutation") for r in examined):
        out.append("")
        out.append(" A skipped residue is replaced by the next one down the ranking, so")
        out.append(" the requested number of residues is still mutated.")
    out.append("")

    # ------------------------------------------------------------- ESM-Scan
    out.append(head("3. ESM-SCAN MUTATION SELECTION"))
    out.append(" Score = logP(mutant) - logP(wild-type) from ESM-1v; higher is better.")
    out.append(" ESM chooses WHICH amino acid to place at each cryptic position;")
    out.append(" the positions themselves come from the cryptic prediction above.")
    out.append("")

    mset = manifest.get("mutation_set")
    if mset:
        out.append(f" Mutation set : {mset}")
        out.append("")
        out.append(" Substitutions are restricted to charged/polar residues on purpose.")
        out.append(" ESM-1v scores evolutionary fitness, so left unrestricted it favours")
        out.append(" whatever preserves the fold -- for a buried hydrophobic residue that")
        out.append(" means another hydrophobic one (ILE -> VAL), which would not open the")
        out.append(" pocket. Burying a charge or polar group is destabilising, which is")
        out.append(" what drives opening, so these scores are expected to be negative.")
        out.append("")

    # Score matrix: every candidate in the selection set, for every residue --
    # including residues that were skipped.
    cols = []
    for e in esm:
        for a in e.get("selection_set", []):
            three = THREE_OF.get(a, a)
            if three not in cols:
                cols.append(three)
    cols = sorted(cols)

    # A restricted set fits as a matrix; the unrestricted 19 would run ~170
    # columns wide, so fall back to the compact listing there.
    if cols and len(cols) <= 12:
        hdr = "   " + f"{'Residue':<10}" + "".join(f"{c:>8}" for c in cols) + "   chosen"
        out.append(hdr)
        out.append("   " + "-" * (len(hdr) - 3))
        for e in esm:
            res = f"{e.get('wt_aa3','?')}{e.get('resid','?')}"
            scores = {c["mut_aa3"]: c["esm_score"]
                      for c in e.get("all_candidates_ranked", e.get("candidates_ranked", []))}
            cells = "".join(
                f"{scores[c]:>8.2f}" if c in scores else f"{'-':>8}" for c in cols)
            if e.get("skip_mutation"):
                chosen = "SKIPPED (wt already in set)"
            else:
                chosen = f"{e.get('best_mut_aa3','?')} ({e.get('best_score', 0):+.2f})"
            out.append(f"   {res:<10}{cells}   {chosen}")
        out.append("")
        out.append("   '-' marks the wild-type residue, which is never a candidate.")
    else:
        # Unrestricted run: fall back to the original compact listing.
        out.append("   Residue      Chosen    Score     Next best alternatives")
        out.append("   -----------  --------  --------  ------------------------------------")
        for e in esm:
            res = f"{e.get('wt_aa3','?')}{e.get('resid','?')}"
            alts = "; ".join(f"{c['mut_aa3']}({c['esm_score']:+.2f})"
                             for c in e.get("candidates_ranked", [])[1:4])
            # Skipped residues carry None for both fields.
            chosen = e.get("best_mut_aa3") or "SKIPPED"
            sc = e.get("best_score")
            sc_txt = f"{sc:>+8.4f}" if isinstance(sc, (int, float)) else f"{'-':>8}"
            out.append(f"   {res:<11}  {chosen:<8}  {sc_txt}  {alts}")
    out.append("")
    out.append(f" Full ranking of all 19 substitutions per site: {base}_esm_summary.csv")
    out.append("")

    # ----------------------------------------------------------- mutagenesis
    engine = manifest.get("mutation_engine", "engine not recorded")
    out.append(head(f"4. IN SILICO MUTAGENESIS ({engine})"))
    mode = manifest.get("mode", "?")
    n_scored = manifest.get("n_residues_scored")
    n_mut = manifest.get("n_residues_mutated")
    n_skip = manifest.get("n_residues_skipped")
    if n_scored is not None:
        if n_req is not None:
            out.append(f" Mutations requested : {n_req}")
        out.append(f" Residues examined   : {n_scored}  (crypticity ranks 1-{n_scored})")
        out.append(f" Residues mutated    : {n_mut}")
        if n_skip:
            out.append(f" Residues skipped    : {n_skip}  "
                       f"(wild type already charged/polar -- see section 2)")
        if n_req is not None and n_mut is not None and n_mut < n_req:
            out.append(f" WARNING: only {n_mut} of the {n_req} requested residues could be")
            out.append(f"          mutated; no other residue in chain {chain} qualifies.")
        out.append("")
    out.append(f" Mode : {mode}")
    if mode == "combined":
        out.append("        all mutations applied sequentially into ONE structure;")
        out.append("        each mutation is relaxed in the presence of the previous ones.")
    else:
        out.append("        each mutation applied separately to the wild-type structure.")
    out.append("")
    mutants = manifest.get("mutants", [])
    applied = []
    for mu in mutants:
        if mu.get("residue") == "combined":
            applied = mu.get("mutations", [])
            out.append(" Applied in this order:")
            for i, mm in enumerate(applied, 1):
                out.append(f"   {i}. {mm['wt']}{mm['resid']} -> {mm['mut']}"
                           f"   (ESM {mm.get('esm_score', 0):+.4f})")
            out.append("")
            out.append(f" Output structure : {mu.get('pdb_file')}")
        else:
            out.append(f"   {mu.get('residue')} -> {mu.get('mut')}   ->  {mu.get('pdb_file')}")
            applied.append({"wt": mu.get("wt"), "resid": mu.get("resid"), "mut": mu.get("mut")})
    out.append("")

    # -------------------------------------------------------------- sequences
    out.append(head("5. SEQUENCES"))
    mut_pdb = None
    for mu in mutants:
        if mu.get("pdb_file"):
            mut_pdb = workdir / mu["pdb_file"]
    mut_seq, mut_ids = chain_sequence(mut_pdb, chain) if mut_pdb else ("", [])

    out.append(f" Wild-type (chain {chain}, {len(wt_seq)} aa)")
    out.append("")
    out.append(f" >{pdb_id}_{chain}|wild-type|{len(wt_seq)}aa")
    out.append(wrap_fasta(wt_seq))
    out.append("")
    if mut_seq:
        out.append(f" Mutant ({len(applied)} mutations, {len(mut_seq)} aa)")
        out.append("")
        out.append(f" >{pdb_id}_{chain}|mutant|{len(applied)}mut|{len(mut_seq)}aa")
        out.append(wrap_fasta(mut_seq))
        out.append("")
        if len(wt_seq) == len(mut_seq):
            diffs = [(i, a, b) for i, (a, b) in enumerate(zip(wt_seq, mut_seq)) if a != b]
            out.append(f" Differences vs wild-type : {len(diffs)}")
            for i, a, b in diffs:
                rid = wt_ids[i] if i < len(wt_ids) else "?"
                out.append(f"   seq position {i+1:<5} (PDB resid {rid})  {a} -> {b}")
            if len(diffs) != len(applied):
                out.append(f"   NOTE: {len(applied)} mutations were requested but "
                           f"{len(diffs)} sequence differences are present.")
        else:
            out.append(f" NOTE: length mismatch, wild-type {len(wt_seq)} vs mutant {len(mut_seq)};"
                       " sequence diff skipped.")
    else:
        out.append(" Mutant sequence unavailable (no mutant structure found).")
    out.append("")

    # --------------------------------------------------------------- ensemble
    out.append(head(words["heading"]))
    n = ensemble_frames(workdir)
    reference_not_the_fold = False
    if ensemble_engine == "bioemu2":
        # BioEmu2 is given a sequence, not a structure, and frames can be
        # dropped after generation; both are said here, per ensemble.
        mutant_record = read_json(workdir / "ensemble_output_bioemu2" / "sampling.json")
        wt_record = read_json(workdir / "wt_ensemble_bioemu2" / "sampling.json")
        image = (mutant_record or wt_record or {}).get("image") or {}
        if image:
            out.append(f" BioEmu2          : commit {str(image.get('BIOEMU2_COMMIT', '?'))[:12]}, "
                       f"checkpoint {image.get('BIOEMU2_CHECKPOINT', '?')}, "
                       f"torch {image.get('BIOEMU2_TORCH', '?')}")
        starts = {r.get("start", "sequence") for r in (mutant_record, wt_record) if r}
        if starts == {"structure"}:
            out.append(" Method           : each frame is an independent sample of where the starting")
            out.append("                    STRUCTURE could be after the time lag (BioEmu2 propagation).")
            out.append("                    Nothing is simulated: the lag is an input to the model, and")
            out.append("                    sets how far the frames spread from the start. The frames")
            out.append("                    are a set of samples, not a trajectory.")
        elif starts == {"sequence"}:
            out.append(" Method           : sampled from the SEQUENCE and the alignment only. BioEmu2")
            out.append("                    was not given the coordinates of the input structure; they")
            out.append("                    were used to read the residue order and to find disulfides.")
        elif starts:
            out.append(" Method           : *** the two ensembles were started DIFFERENTLY (one from the")
            out.append("                    structure, one from the sequence). They are not comparable. ***")
        out.append("")
        bioemu2_block(out, "MUTANT ensemble", mutant_record, reference=False)
        bioemu2_block(out, "WILD-TYPE ensemble", wt_record, reference=True)
        reference_not_the_fold = fold_check_failed(wt_record)
        out.append("")
    if n is not None:
        out.append(f" Frames generated : {n}" if ensemble_engine == "asam"
                   else f" Frames kept      : {n}   (ensemble_output.traj.dcd)")
        out.append(f" Input structure  : {manifest.get('sam2_input')}")
        out.append(" Files            : ensemble_output.top.pdb, ensemble_output.traj.dcd")
        clusters = cluster_meta(workdir)
        if clusters and clusters.get("ASAM_USED_CLUSTERING") == "true":
            out.append(f" Clusters         : {clusters.get('ASAM_N_CLUSTERS_USED')} representative frames"
                       " (PCA + k-means on CA coordinates)")
            out.append(" Representatives  : ensemble_clusters/clustering/cluster_representatives.dcd")
        elif clusters:
            out.append(" Clusters         : skipped (too few frames to cluster)")
        else:
            out.append(" Clusters         : not run (clustering stage failed or was skipped)")
        out.append("")
        out.extend(words["numbering_note"])
    else:
        out.append(words["no_ensemble"])
    out.append("")

    # ------------------------------------------------- pocket quantification
    out.append(head("7. CRYPTIC POCKET QUANTIFICATION"))
    if reference_not_the_fold:
        # The numbers that follow look like any other result. Say, right above
        # them, that they are not one.
        out.append(" *** READ SECTION 6 FIRST. The wild-type ensemble failed the fold check: no ***")
        out.append(" *** frame resembles the input structure. Every number below was measured  ***")
        out.append(" *** on ensembles that are not this protein, and is NOT a result about it.  ***")
        out.append("")
    pocket = read_json(workdir / "pocket_analysis" / "pocket_summary.json")
    if not pocket:
        out.append(" Not run (Stage 10 was disabled, or it failed).")
    else:
        res = pocket.get("cryptic_residues", [])
        out.append(words["cryptic_label"]
                   + f"{', '.join(str(r) for r in res)}")
        out.append(f" Detection                         : "
                   f"{'fpocket -P (guided)' if pocket.get('guided') else 'unguided + matching'}")
        out.append(f" fpocket -u                        : "
                   f"{pocket.get('fpocket_min_explicit_u', '?')}")
        out.append(f" fpocket build                     : "
                   f"{pocket.get('fpocket_version', 'unknown')}")
        out.append(f" Backbone-RMSD reference           : "
                   f"{pocket.get('rmsd_reference', '?')}")
        out.append("")

        def pocket_block(tag, d):
            if not d:
                return
            out.append(f" {tag}")
            out.append(f"   frames analysed          : {d.get('n_frames', '?')}"
                       + (f"   ({d['n_failed']} detector failures)"
                          if d.get("n_failed") else ""))
            of = d.get("open_fraction")
            out.append(f"   pocket open              : {d.get('n_open', '?')}"
                       + (f"  ({100 * of:.1f} %)" if isinstance(of, float) else ""))
            out.append(f"   mean volume, all frames  : "
                       f"{d.get('mean_volume_all', float('nan')):.1f} A^3")
            out.append(f"   mean volume, open frames : "
                       f"{d.get('mean_volume_open', float('nan')):.1f} A^3")
            out.append(f"   cryptic-residue SASA     : "
                       f"{d.get('mean_cryptic_sasa', float('nan')):.1f} A^2")
            out.append(f"   non-cryptic pocket vol   : "
                       f"{d.get('mean_noncryptic_volume', float('nan')):.1f} A^3")
            out.append("")

        pocket_block("WILD TYPE", pocket.get("wildtype"))
        pocket_block("MUTANT", pocket.get("mutant"))

        comp = pocket.get("comparison")
        if comp:
            out.append(" MUTANT vs WILD TYPE")
            out.append(f"   delta mean volume        : "
                       f"{comp.get('delta_mean_volume_A3', float('nan')):+.1f} A^3")
            out.append(f"   fold change              : "
                       f"{comp.get('fold_change_volume', float('nan')):.2f} x")
            out.append(f"   delta open fraction      : "
                       f"{100 * comp.get('delta_open_fraction', float('nan')):+.1f} pp")
            if "cliffs_delta" in comp:
                out.append(f"   Cliff's delta            : "
                           f"{comp['cliffs_delta']:+.3f}   (effect size)")
            out.append(f"   delta non-cryptic volume : "
                       f"{comp.get('delta_noncryptic_volume_A3', float('nan')):+.1f} A^3"
                       "   <-- specificity control")
            out.append(f"   delta radius of gyration : "
                       f"{comp.get('delta_rg_A', float('nan')):+.3f} A")
            out.append("")
            out.append(" A 'closed' frame is a result: the detector ran and found no")
            out.append(" cavity. A 'detector failure' is a tool error and is counted")
            out.append(" separately, so a broken detector can never be read as a")
            out.append(" negative biological finding.")
        else:
            out.append(" No wild-type ensemble, so there is no reference. A pocket")
            out.append(" volume on its own carries no meaning.")
    out.append("")

    figs = sorted((workdir / "figures").glob("*.pdf")) if (workdir / "figures").is_dir() else []
    if figs:
        out.append(f" Figures written : {len(figs)}")
        for f in figs:
            out.append(f"     {f.name}")
        out.append("")

    # ---------------------------------------------------------------- files
    out.append(head("8. WHICH FILE TO USE"))
    out.append(" To dock against the opened pocket (ensemble docking):")
    out.append("     ensemble_clusters/clustering/cluster_representatives.dcd")
    out.append("     with ensemble_output.top.pdb as its topology; populations are in")
    out.append("     cluster_representatives.json. NOTE these carry the engineered")
    out.append("     substitutions, not the wild-type sequence.")
    out.append(" To look at or re-analyse every conformation:")
    out.append("     ensemble_output.traj.dcd + ensemble_output.top.pdb   (mutant)")
    out.append("     wt_ensemble.traj.dcd     + wt_ensemble.top.pdb       (wild type)")
    out.append(" To see whether the pocket opened, and by how much:")
    out.append("     pocket_analysis/pocket_report.txt, then the figures/ directory")
    out.append(" To do your own statistics, frame by frame:")
    out.append("     pocket_analysis/mutant_pocket.csv and wildtype_pocket.csv")
    out.append(" To see which residues were mutated to what, and why:")
    out.append("     the *_manifest.json and *_esm_summary.csv files")
    out.append(" To repeat this run exactly:")
    out.append("     run_settings.txt")
    out.append("")
    out.append(words["numbers_are"])
    out.append(" numbers in the manifest, the mutant PDB and the ESM tables are the")
    out.append(" depositors'. pocket_report.txt prints the mapping between the two.")
    out.append("")

    out.append(head("9. FILES IN THIS ARCHIVE"))
    kept_frames = 0
    for f in sorted(workdir.rglob("*")):
        if not f.is_file():
            continue
        rel = str(f.relative_to(workdir))
        if rel.startswith("pocket_analysis/frames/"):
            kept_frames += 1          # thousands of files; summarized below
            continue
        out.append(f"   {rel:<46} {f.stat().st_size:>13,} B  {note_for(rel, words['name'])}")
    if kept_frames:
        out.append(f"   pocket_analysis/frames/  ({kept_frames:,} files)"
                   "    every frame as a PDB, with fpocket's output for it")
    out.append("   (plus this report and the two .fasta files, written afterwards)")
    out.append("")
    out.append(rule("="))
    out.append(" End of report")
    out.append(rule("="))

    return "\n".join(out) + "\n", (pdb_id, chain, wt_seq, mut_seq, len(applied), jobname)


def main():
    p = argparse.ArgumentParser(description="Build the CryptiScan run report")
    p.add_argument("--workdir", required=True)
    p.add_argument("--jobname", default=None)
    p.add_argument("--container", default=None)
    p.add_argument("--output", default=None,
                   help="Report path (default <workdir>/<jobname>_report.txt)")
    p.add_argument("--engine", default="asam", choices=sorted(ENGINES),
                   help="program that generated the ensembles (default: asam, which "
                        "leaves the report exactly as it has always been)")
    a = p.parse_args()

    workdir = Path(a.workdir)
    text, (pdb_id, chain, wt_seq, mut_seq, n_mut, jobname) = build(
        workdir, a.jobname, a.container, a.engine)

    # Named after the job, so reports stay identifiable once they are pulled
    # out of their run directories and collected together.
    out = Path(a.output) if a.output else workdir / f"{jobname}_report.txt"
    out.write_text(text)
    print(f"[REPORT] wrote {out}", file=sys.stderr)

    if wt_seq:
        f = workdir / f"{pdb_id}_{chain}_wildtype.fasta"
        f.write_text(f">{pdb_id}_{chain}|wild-type|{len(wt_seq)}aa\n{wrap_fasta(wt_seq)}\n")
        print(f"[REPORT] wrote {f}", file=sys.stderr)
    if mut_seq:
        f = workdir / f"{pdb_id}_{chain}_mutant.fasta"
        f.write_text(f">{pdb_id}_{chain}|mutant|{n_mut}mut|{len(mut_seq)}aa\n{wrap_fasta(mut_seq)}\n")
        print(f"[REPORT] wrote {f}", file=sys.stderr)


if __name__ == "__main__":
    main()
