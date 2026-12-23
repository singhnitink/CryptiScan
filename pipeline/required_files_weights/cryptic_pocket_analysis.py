#!/usr/bin/env python3
"""
cryptic_pocket_analysis.py  --  CryptiScan Stage 9
==================================================
Quantify the CRYPTIC POCKET ONLY across generative (aSAM) ensembles, and report
how much its volume changes in the mutant relative to the wild type.

The pocket of interest is pinned to the predicted cryptic residues in two ways:

  1. fpocket is run with -P, which guides alpha-sphere clustering to collect the
     spheres in contact with those residues. The pocket is therefore DEFINED by
     the cryptic site rather than found generically and matched afterwards.
     (Disable with --no-guided if your fpocket build predates -P.)

  2. Among the pockets fpocket reports, the cryptic pocket is identified by
     residue overlap with the cryptic site AND proximity of its centroid to the
     cryptic-residue centroid. Both criteria must pass, so a large neighbouring
     pocket that merely brushes one cryptic residue is rejected.

A frame in which no pocket satisfies both criteria is a genuinely CLOSED frame
and enters the statistics with volume 0 -- not as missing data. That is what
makes the open fraction meaningful.

fpocket treats every structure independently, so NO TRAJECTORY ALIGNMENT IS
NEEDED. aSAM frames are independent samples, which matches this exactly. The
frame index is a label, not a time: results are reported as distributions, and
because the samples are independent the standard error is sigma/sqrt(N) with no
block averaging or autocorrelation correction.

Usage
-----
Mutant vs wild type (what you want):

    python cryptic_pocket_analysis.py \
        --mutant-top mut/ensemble_output.top.pdb \
        --mutant-dcd mut/ensemble_output.traj.dcd \
        --wt-top      wt/ensemble_output.top.pdb \
        --wt-dcd      wt/ensemble_output.traj.dcd \
        --residues 200 205 233 235 255 \
        --outdir pocket_analysis --nproc 8

Single ensemble (no comparison):

    python cryptic_pocket_analysis.py \
        --mutant-top ... --mutant-dcd ... --residues ... --outdir ...

RESIDUE NUMBERING: aSAM renumbers residues from 0, so the numbers in
ensemble_output.top.pdb are NOT the original PDB numbers. This script prints the
residue NAME at every number you pass -- verify them before trusting anything.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import mdtraj as md


# ===========================================================================
# fpocket output parsing
# ===========================================================================
VERSION_FILE = Path("/opt/pipeline/FPOCKET_VERSION.txt")
CONDA_FPOCKET = "/opt/conda/envs/analysis/bin/fpocket"


def _fpocket_version(fpocket_bin, version_file=VERSION_FILE):
    """The resolved fpocket build, recorded alongside the numbers it produced.

    NOT the binary's own output. Running fpocket with no arguments prints a
    banner whose first non-empty line is '***** POCKET HUNTING BEGINS *****',
    and taking that line is what used to get written to pocket_summary.json as
    the version. The banner also carries a stale version string of its own, so
    parsing it harder would not help either. The build recorded at image-build
    time by conda is the only reliable source."""
    # The recorded build describes the binary conda installed. If --fpocket
    # pointed somewhere else, that record says nothing about the program that
    # actually produced these volumes, and reporting it would be a false
    # provenance claim -- the opposite of what this field is for.
    try:
        resolved = shutil.which(fpocket_bin) or str(fpocket_bin)
        if Path(resolved).resolve() != Path(CONDA_FPOCKET).resolve():
            return f"unidentified build at {resolved}"[:120]
    except Exception:
        pass

    try:
        if version_file and Path(version_file).is_file():
            found = _conda_row(Path(version_file).read_text())
            if found:
                return found
    except Exception:
        pass

    # Fall back to asking conda directly, in case the file was not baked in.
    try:
        r = subprocess.run(
            ["/opt/conda/bin/conda", "list", "-n", "analysis", "^fpocket$"],
            capture_output=True, text=True, timeout=30)
        found = _conda_row(r.stdout or "")
        if found:
            return found
    except Exception:
        pass

    return "unknown"


def _conda_row(text):
    """First 'fpocket <version> ...' row in conda list output, or None.

    The shape is checked, not just 'not a comment'. Anything that is not a
    version row -- the hunting banner above all -- must be rejected outright,
    because reporting it as a version is the defect this replaces."""
    for line in text.splitlines():
        line = line.strip()
        if re.match(r"^fpocket\s+\d+(\.\d+)+", line):
            return line[:120]
    return None


def parse_info(info_path):
    """fpocket <name>_info.txt -> {pocket_number: {descriptor: value}}."""
    pockets, cur = {}, None
    with open(info_path) as fh:
        for line in fh:
            line = line.strip()
            m = re.match(r"^Pocket\s+(\d+)\s*:", line)
            if m:
                cur = int(m.group(1))
                pockets[cur] = {}
                continue
            if cur is not None and ":" in line:
                key, val = line.split(":", 1)
                try:
                    pockets[cur][key.strip()] = float(val.strip())
                except ValueError:
                    pass
    return pockets


def read_target_residues(residues_json):
    """Which residues to analyse, in ORIGINAL PDB numbering.

    Accepts either file the pipeline writes, and prefers the manifest:

      <PDB>_manifest.json      the residues the run actually EXAMINED, each
                               carrying target_mut when it was mutated. This is
                               the correct source: since the pipeline walks down
                               the crypticity ranking past residues whose wild
                               type is already charged/polar, the residues that
                               were mutated are NOT necessarily the top-N by
                               score.

      <PDB>_<chain>_cryptic.json   the raw prediction, top-N by score only.
                               Fine when nothing was skipped, wrong otherwise,
                               so it warns.
    """
    data = json.loads(Path(residues_json).read_text())

    if "cryptic_residues" in data:
        entries = data["cryptic_residues"]
        mutated = [r for r in entries if r.get("target_mut")]
        if mutated:
            skipped = len(entries) - len(mutated)
            note = (f"manifest: {len(mutated)} mutated residue(s)"
                    + (f", {skipped} examined-but-skipped excluded" if skipped else ""))
            return [(r["resid"], r.get("resname_3letter", "?")) for r in mutated], note
        return ([(r["resid"], r.get("resname_3letter", "?")) for r in entries],
                "manifest: no residue carries target_mut, using all examined")

    if "top_residues" in data:
        return ([(r["resid"], r.get("resname_3letter", "?"))
                 for r in data["top_residues"]],
                "cryptic prediction: top-N by score. WARNING -- if the run "
                "skipped any residue these are NOT the residues that were "
                "mutated; pass <PDB>_manifest.json instead")

    sys.exit(f"ERROR: {residues_json} has neither 'cryptic_residues' "
             f"(manifest) nor 'top_residues' (cryptic prediction).")


def numbering_words(engine="aSAM"):
    """How the ensemble's residue numbers are named in what this script prints.

    The numbers themselves never depend on the engine: every ensemble this
    script reads counts residues from 0 along the chain, which is what aSAM
    writes and what the BioEmu2 driver reproduces. Only the wording changes,
    so that a BioEmu2 run is not reported as aSAM's. With the default,
    "aSAM", every string is the one this script has always printed."""
    if engine == "aSAM":
        return {"resid": "aSAM resid", "numbering": "aSAM numbering",
                "label": " cryptic residues (aSAM numbering) : ",
                "renumbers": "aSAM renumbers from 0 -- map via sequence position."}
    return {"resid": "ensemble resid", "numbering": "ensemble numbering, from 0",
            "label": " cryptic residues (0-based number) : ",
            "renumbers": f"The {engine} ensemble is numbered from 0 -- map via "
                         f"sequence position."}


def map_pdb_to_asam_resids(residues_json, source_pdb, chain, force=False, engine="aSAM"):
    """Translate the pipeline's cryptic residues into aSAM numbering.

    The pipeline reports residues by their ORIGINAL PDB number; aSAM renumbers
    residues from 0 in sequence order. The i-th residue of the chain that was
    handed to aSAM therefore becomes resid i. This walks the input chain in
    order and returns the index of each cryptic residue, so the pipeline never
    has to hard-code an offset.
    """
    # Walk the chain in file order. Residues are keyed on (number, insertion
    # code): 100, 100A and 100B are three residues, and collapsing them would
    # shift every later index by one and silently measure the wrong pocket.
    order, seen = [], set()
    with open(source_pdb) as fh:
        for line in fh:
            if not line.startswith("ATOM") or len(line) < 27:
                continue
            ch = line[21]
            if ch != chain and ch != " ":
                continue
            try:
                rid = int(line[22:26])
            except ValueError:
                continue
            icode = line[26].strip()
            if (rid, icode) not in seen:
                seen.add((rid, icode))
                order.append((rid, icode, line[17:20].strip()))

    if not order:
        sys.exit(f"ERROR: no residues read from {source_pdb} chain '{chain}'.")

    # First occurrence of each residue NUMBER wins; the cryptic predictor
    # reports bare numbers, so an insertion-coded duplicate is ambiguous.
    index, ambiguous = {}, set()
    for i, (rid, icode, _) in enumerate(order):
        if rid not in index:
            index[rid] = i
        else:
            ambiguous.add(rid)

    wanted, source_note = read_target_residues(residues_json)
    if not wanted:
        sys.exit(f"ERROR: {residues_json} lists no residues.")
    print(f"Residue source: {source_note}")

    mapped, report, mismatched = [], [], []
    for rid, name in wanted:
        if rid not in index:
            sys.exit(f"ERROR: cryptic residue {name}{rid} is not present in "
                     f"{source_pdb} chain {chain}.")
        i = index[rid]
        found = order[i][2]
        flag = ""
        if found != name:
            mismatched.append((name, rid, found, i))
            flag = f"   <-- structure has {found}"
        if rid in ambiguous:
            flag += "   <-- insertion codes share this number; used the first"
        mapped.append(i)
        report.append(f"{name}{rid} -> {numbering_words(engine)['resid']} {i}{flag}")

    print(f"Cryptic residue mapping  ({Path(source_pdb).name} -> "
          f"{numbering_words(engine)['numbering']}):")
    for line in report:
        print(f"    {line}")

    if mismatched:
        print("\nERROR: residue identities do not match the cryptic prediction.")
        print("  The usual cause is passing the MUTANT structure as --source-pdb.")
        print("  Mapping must use the WILD-TYPE chain (the Stage 2 output,")
        print("  e.g. 1jwp.pdb), whose residue names match the Stage 3 JSON.")
        print("  Mutagenesis preserves numbering and residue order, so the")
        print("  wild-type chain maps correctly for both ensembles.")
        print("  Override with --force-mapping only if you are certain.")
        if not force:
            sys.exit(1)
        print("  --force-mapping given: continuing anyway.\n")

    return sorted(mapped)


def lining_residues_and_centroid(atm_pdb):
    """Residue numbers lining a pocket, and the centroid of its lining atoms."""
    resids, xyz = set(), []
    with open(atm_pdb) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 54:
                try:
                    resids.add(int(line[22:26]))
                    xyz.append((float(line[30:38]),
                                float(line[38:46]),
                                float(line[46:54])))
                except ValueError:
                    pass
    centroid = np.array(xyz).mean(axis=0) if xyz else None
    return resids, centroid


# ===========================================================================
# per-frame worker
# ===========================================================================
# Where to keep each frame's structure and fpocket output, or None to discard
# them (the default). Set in every worker by the pool initializer, so it does
# not depend on how the platform starts worker processes.
KEEP_FRAMES_DIR = None


def _init_worker(keep_dir):
    global KEEP_FRAMES_DIR
    KEEP_FRAMES_DIR = keep_dir


def _dispose(out_dir, pdb_path):
    """Finish with one frame's fpocket output: discard it, or -- with
    --keep-frames -- move it, and the frame it was computed from, into the
    job directory. A frame for which fpocket found nothing has no output
    directory; its structure is kept all the same, so every frame is there to
    look at. Keeping must never cost the analysis: any failure to move falls
    back to discarding."""
    out_dir, pdb_path = Path(out_dir), Path(pdb_path)
    if KEEP_FRAMES_DIR is not None:
        try:
            dest = Path(KEEP_FRAMES_DIR)
            if pdb_path.is_file():
                shutil.copy(str(pdb_path), str(dest / pdb_path.name))
            if out_dir.is_dir():
                shutil.move(str(out_dir), str(dest / out_dir.name))
            return
        except Exception:
            pass
    shutil.rmtree(out_dir, ignore_errors=True)


def analyse_frame(task):
    """Run fpocket on one frame and return descriptors of the cryptic pocket."""
    (idx, pdb_path, cryptic, site_centroid, min_overlap,
     max_dist, fpocket_bin, guide_str, min_explicit, do_specificity) = task

    pdb_path = Path(pdb_path)
    out_dir = pdb_path.with_name(pdb_path.stem + "_out")

    closed = {"frame": idx, "status": "closed", "volume": 0.0, "drug_score": 0.0,
              "n_alpha": 0, "total_sasa": 0.0, "apolar_sasa": 0.0,
              "hydrophobicity": np.nan, "overlap": 0, "dist": np.nan,
              # specificity control: every other pocket fpocket found in this
              # frame. Free -- fpocket reports them all whether we ask or not.
              "n_pockets": 0, "other_volume": 0.0, "lining": []}

    # The specificity control needs the pockets fpocket finds WITHOUT guidance:
    # a guided run reports only the cryptic pocket, so summing "every other
    # pocket" over it always yields zero. Run the unguided pass first, on its
    # own copy of the frame, and keep its pocket count and total volume.
    n_pockets_unguided, vol_unguided = 0, 0.0
    if do_specificity:
        up = pdb_path.with_name(pdb_path.stem + "_u.pdb")
        try:
            shutil.copy(str(pdb_path), str(up))
            subprocess.run([fpocket_bin, "-f", str(up)],
                           capture_output=True, timeout=600)
            uinfo = up.with_name(up.stem + "_out") / f"{up.stem}_info.txt"
            if uinfo.is_file():
                upk = parse_info(uinfo)
                n_pockets_unguided = len(upk)
                vol_unguided = float(sum(d.get("Volume", 0.0)
                                         for d in upk.values()))
        except Exception:
            pass
        finally:
            shutil.rmtree(up.with_name(up.stem + "_out"), ignore_errors=True)
            up.unlink(missing_ok=True)

    cmd = [fpocket_bin, "-f", str(pdb_path)]
    if guide_str:
        # -u is NOT optional. An alpha sphere is kept only if at least
        # min_n_explicit_pocket_atoms of its FOUR contact atoms belong to the
        # listed residues (src/voronoi.c:997). fpocket's default is 4, i.e. all
        # four, which for a site of five residues retains almost nothing: every
        # frame comes back "No Pockets Found while refining". This parameter
        # changes the absolute volume, so it is held fixed across both
        # ensembles of a run and recorded in pocket_summary.json.
        cmd += ["-P", guide_str, "-u", str(min_explicit)]

    try:
        proc = subprocess.run(cmd, capture_output=True, timeout=600, text=True)
    except Exception as exc:
        _dispose(out_dir, pdb_path)
        return {**closed, "status": "fpocket_failed", "volume": np.nan,
                "n_pockets": n_pockets_unguided,
                "other_volume": vol_unguided, "error": repr(exc)[:160]}

    info = out_dir / f"{pdb_path.stem}_info.txt"
    if not info.is_file():
        # No info.txt has two very different causes and they must not be
        # merged. fpocket exits 0 and says "No Pockets Found" for a genuinely
        # CLOSED frame, which is a result; anything else is a TOOL FAILURE and
        # has to be visible as one, or a broken detector reads as a negative
        # biological finding.
        msg = (proc.stdout or "") + (proc.stderr or "")
        benign = ("No Pockets Found" in msg or "no pockets found" in msg
                  or "No pocket to reindex" in msg)
        _dispose(out_dir, pdb_path)
        if benign and proc.returncode == 0:
            return {**closed, "n_pockets": n_pockets_unguided,
                    "other_volume": vol_unguided}
        return {**closed, "status": "fpocket_failed", "volume": np.nan,
                "n_pockets": n_pockets_unguided, "other_volume": vol_unguided,
                "error": msg[-160:]}

    pockets = parse_info(info)
    all_vol = {p: d.get("Volume", 0.0) for p, d in pockets.items()}
    n_pockets = len(pockets)

    # ---- identify the cryptic pocket: overlap AND proximity ---------------
    best, best_ov, best_dist, best_lining = None, 0, np.nan, set()
    for pnum in pockets:
        # info.txt and the files on disk BOTH number from 1: "Pocket 1 :" in
        # info.txt corresponds to pockets/pocket1_atm.pdb. Subtracting one here
        # looked for pocket0_atm.pdb, which never exists, so every pocket was
        # skipped and every frame was reported closed even when detection had
        # worked.
        atm = out_dir / "pockets" / f"pocket{pnum}_atm.pdb"
        if not atm.is_file():
            continue
        resids, centroid = lining_residues_and_centroid(atm)
        ov = len(resids & cryptic)
        if ov < min_overlap or centroid is None:
            continue
        d = float(np.linalg.norm(centroid - site_centroid))
        if d > max_dist:
            continue                      # near the right residues but elsewhere
        # more shared lining residues wins; ties broken by proximity
        if ov > best_ov or (ov == best_ov and best is not None and d < best_dist):
            best, best_ov, best_dist, best_lining = pnum, ov, d, resids

    if best is None:
        _dispose(out_dir, pdb_path)
        # Every pocket in this frame is a non-cryptic one.
        return {**closed, "n_pockets": n_pockets_unguided,
                "other_volume": vol_unguided}

    d = pockets[best]
    result = {
        "frame": idx,
        "status": "open",
        "volume": d.get("Volume", np.nan),
        "drug_score": d.get("Druggability Score", np.nan),
        "n_alpha": d.get("Number of Alpha Spheres", 0),
        "total_sasa": d.get("Total SASA", np.nan),
        "apolar_sasa": d.get("Apolar SASA", np.nan),
        "hydrophobicity": d.get("Hydrophobicity score", np.nan),
        "overlap": best_ov,
        "dist": best_dist,
        # SPECIFICITY CONTROL: summed volume of every pocket that is NOT the
        # cryptic one. If the mutation opens the cryptic site specifically,
        # this stays flat between wild type and mutant while the cryptic
        # volume rises. Costs nothing -- fpocket already found these.
        # From the UNGUIDED pass: every pocket on this frame, minus the
        # cryptic one, so a general loosening of the surface is separable from
        # a site-specific opening.
        "n_pockets": n_pockets_unguided,
        "other_volume": max(vol_unguided - d.get("Volume", 0.0), 0.0),
        # which residues line the pocket, for the per-residue persistence map
        "lining": sorted(best_lining),
    }
    _dispose(out_dir, pdb_path)
    return result


# ===========================================================================
# global integrity controls
# ===========================================================================
def paired_backbone(top, ref_top):
    """Backbone atoms of two topologies, paired by residue ORDER and atom NAME.

    Returns two equal-length lists of atom indices. The two structures hold
    the same chain but need not number or order their atoms alike: the input
    structure keeps the depositors' residue numbers and may lack an atom,
    while aSAM renumbers from 1. Pairing by position in the chain and by atom
    name is immune to both; pairing by raw index, which an earlier version
    did, silently misaligns everything after the first missing atom.
    Raises ValueError if the two do not hold the same number of residues."""
    mine, theirs = list(top.residues), list(ref_top.residues)
    if len(mine) != len(theirs):
        raise ValueError(f"{len(mine)} residues against {len(theirs)} in the reference")
    a_idx, b_idx = [], []
    for ra, rb in zip(mine, theirs):
        a = {at.name: at.index for at in ra.atoms}
        b = {at.name: at.index for at in rb.atoms}
        for name in ("N", "CA", "C", "O"):
            if name in a and name in b:
                a_idx.append(a[name])
                b_idx.append(b[name])
    return a_idx, b_idx


def structural_metrics(traj, cv_a=None, cv_b=None, ref=None):
    """Whole-protein descriptors that answer the obvious objection.

    Burying five polar groups is a deliberate destabilisation, so a reviewer
    will ask whether the 'pocket' is simply local unfolding. These are the
    cheapest possible answers: if the mutant's radius of gyration, backbone
    RMSD and secondary-structure content match the wild type's, the fold is
    intact and the volume change is a real cavity, not disorder.

    Optionally also computes a collective variable: the distance between the
    centroids of two residue groups (the inter-helix distance used as a CV in
    the underlying mutagenesis study), letting the generative ensemble be
    compared directly against published molecular-dynamics results.
    """
    bb = traj.top.select("backbone")
    ca = traj.top.select("name CA")
    out = {}

    # Radius of gyration -- global compactness. A mutant that unfolded would
    # show a shifted, broadened distribution.
    out["rg"] = md.compute_rg(traj) * 10.0                       # nm -> A

    # Backbone RMSD against ONE COMMON REFERENCE shared by both ensembles.
    # Referring each ensemble to its own frame 0 makes the two numbers
    # incomparable: on 2FJY that produced Cliff's delta = -0.84 in a control
    # that should be flat, purely because the wild-type frame 0 happened to sit
    # further from its own centroid, while RMSF showed identical spread. The
    # per-trajectory value is kept alongside as rmsd_ownref for comparison.
    out["rmsd_ownref"] = md.rmsd(traj, traj, frame=0, atom_indices=bb) * 10.0
    if ref is not None:
        mine, theirs = paired_backbone(traj.top, ref.top)
        out["rmsd"] = md.rmsd(traj, ref, frame=0, atom_indices=mine,
                              ref_atom_indices=theirs) * 10.0
    else:
        out["rmsd"] = out["rmsd_ownref"]

    # Per-residue RMSF. Computed on a copy so the superposition cannot
    # perturb the coordinates fpocket is about to be given.
    tr = md.Trajectory(traj.xyz.copy(), traj.top)
    tr.superpose(tr, frame=0, atom_indices=bb)
    mean_xyz = tr.xyz[:, ca, :].mean(axis=0)
    out["rmsf"] = np.sqrt(
        ((tr.xyz[:, ca, :] - mean_xyz) ** 2).sum(axis=2).mean(axis=0)) * 10.0
    out["rmsf_resseq"] = np.array([traj.top.atom(i).residue.resSeq for i in ca])

    # Secondary structure content. mdtraj's DSSP needs no external binary.
    try:
        dssp = md.compute_dssp(traj, simplified=True)             # H / E / C
        out["frac_helix"] = (dssp == "H").mean(axis=1)
        out["frac_sheet"] = (dssp == "E").mean(axis=1)
    except Exception as e:
        print(f"    (DSSP unavailable: {type(e).__name__}; skipping "
              f"secondary structure)")
        out["frac_helix"] = np.full(traj.n_frames, np.nan)
        out["frac_sheet"] = np.full(traj.n_frames, np.nan)

    # Optional collective variable: centroid separation of two residue groups.
    if cv_a and cv_b:
        ia = traj.top.select("resSeq " + " ".join(str(r) for r in cv_a))
        ib = traj.top.select("resSeq " + " ".join(str(r) for r in cv_b))
        if ia.size and ib.size:
            ca_ = traj.xyz[:, ia, :].mean(axis=1)
            cb_ = traj.xyz[:, ib, :].mean(axis=1)
            out["cv"] = np.linalg.norm(ca_ - cb_, axis=1) * 10.0
        else:
            print("    (CV groups matched no atoms; skipping)")
            out["cv"] = np.full(traj.n_frames, np.nan)
    else:
        out["cv"] = np.full(traj.n_frames, np.nan)

    return out


# ===========================================================================
# one ensemble
# ===========================================================================
def analyse_ensemble(label, top_pdb, dcd, residues, args, chain="A", ref=None):
    traj = md.load(dcd, top=top_pdb, stride=args.stride)
    print(f"\n[{label}] {traj.n_frames} frames / {traj.n_atoms} atoms "
          f"(stride {args.stride})")

    cryptic = set(residues)
    present = {r.resSeq: r.name for r in traj.top.residues if r.resSeq in cryptic}
    print(f"[{label}] cryptic sites in this topology:")
    for r in sorted(cryptic):
        print(f"           resid {r:<6} {present.get(r, '*** NOT FOUND ***')}")
    missing = cryptic - set(present)
    if missing:
        sys.exit(f"ERROR [{label}]: residues {sorted(missing)} absent from "
                 f"{top_pdb}. "
                 + numbering_words(getattr(args, "engine_label", "aSAM"))["renumbers"])

    # Per-frame centroid of the cryptic residues (Angstrom), used to keep the
    # identified pocket physically at the cryptic site.
    idx_cryptic = traj.top.select(
        "resSeq " + " ".join(str(r) for r in sorted(cryptic)))
    centroids = traj.xyz[:, idx_cryptic, :].mean(axis=1) * 10.0

    # SASA of the cryptic residues: cheap, and a pocket-detector-free cross-check
    sasa_all = md.shrake_rupley(traj, mode="residue")
    cols = [i for i, r in enumerate(traj.top.residues) if r.resSeq in cryptic]
    sasa = sasa_all[:, cols].sum(axis=1) * 100.0            # nm^2 -> A^2

    # Global integrity controls (seconds, and they pre-empt the main objection)
    print(f"[{label}] computing structural controls (Rg, RMSD, RMSF, DSSP) ...")
    struct = structural_metrics(traj, args.cv_group_a, args.cv_group_b, ref=ref)

    # The chain letter written into each frame, which is what -P must match.
    frame_chain = "A"
    try:
        ch = {traj.top.atom(i).residue.chain.index for i in range(min(50, traj.n_atoms))}
        if len(ch) == 1:
            frame_chain = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[sorted(ch)[0] % 26]
    except Exception:
        pass

    # fpocket -P string: resnum:insertion:chain, residues joined by '.'
    #
    # The insertion field MUST be a literal '-', not empty. fpocket splits each
    # residue on ':' with strtok_r, which COLLAPSES the empty field, and the
    # switch that consumes the pieces (src/fparams.c:300) has no break
    # statements, so with "127::A" the insertion code ends up holding the chain
    # letter and the match at src/voronoi.c:942 fails for every residue. The
    # "127::A" form in fpocket's own source comment therefore cannot work.
    #
    # The chain letter must be the chain AS WRITTEN IN THE FRAME, which mdtraj
    # writes as 'A' for a single-chain topology regardless of which chain was
    # originally selected. Passing the user's --chain here would silently match
    # nothing whenever a chain other than A is selected.
    guide = None
    if not args.no_guided:
        guide = ".".join(f"{r}:-:{frame_chain}" for r in sorted(cryptic))

    # fpocket builds its output paths with C string operations and CANNOT
    # write into a directory whose name contains a space: it prints
    # "could not be opened" for every output file and leaves no info.txt.
    # The label here is "wild type", so an unsanitised prefix made EVERY
    # wild-type frame fail while the mutant succeeded, which looks like a
    # one-sided biological result rather than the path bug it is.
    safe_label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)
    tmp = Path(tempfile.mkdtemp(prefix=f"fp_{safe_label}_"))
    try:
        print(f"[{label}] writing frames ...")
        tasks = []
        for i in range(traj.n_frames):
            p = tmp / f"f{i:06d}.pdb"
            traj[i].save_pdb(str(p))
            tasks.append((i, str(p), cryptic, centroids[i], args.min_overlap,
                          args.max_dist, args.fpocket, guide, args.min_explicit,
                          not args.no_specificity))

        print(f"[{label}] running fpocket "
              f"({'guided -P' if guide else 'unguided'}, {args.nproc} workers) ...")
        keep_dir = None
        if getattr(args, "keep_frames", False):
            keep_dir = Path(args.outdir) / "frames" / safe_label
            keep_dir.mkdir(parents=True, exist_ok=True)
            print(f"[{label}] keeping every frame and its fpocket output in {keep_dir}")
        with Pool(args.nproc, initializer=_init_worker,
                  initargs=(str(keep_dir) if keep_dir else None,)) as pool:
            results = pool.map(analyse_frame, tasks, chunksize=8)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    results.sort(key=lambda r: r["frame"])
    for i, r in enumerate(results):
        r["cryptic_sasa"] = float(sasa[i])
        r["rg"] = float(struct["rg"][i])
        r["rmsd"] = float(struct["rmsd"][i])
        r["rmsd_ownref"] = float(struct["rmsd_ownref"][i])
        r["frac_helix"] = float(struct["frac_helix"][i])
        r["frac_sheet"] = float(struct["frac_sheet"][i])
        r["cv"] = float(struct["cv"][i])
    return results, struct


def json_safe(obj):
    """A copy of obj that is valid JSON. Python writes NaN and Infinity as
    bare words, which no strict JSON parser accepts. A field whose value is
    not a finite number -- a quantity that was not computed, or a ratio with
    a zero denominator -- is left out, so a reader sees it as absent rather
    than as a value it cannot parse. (Readers in this pipeline already treat
    a missing field as "not available".)"""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if isinstance(v, (float, np.floating)) and not np.isfinite(v):
                continue
            out[k] = json_safe(v)
        return out
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (float, np.floating)):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def has_cv(results):
    """True if a collective variable was actually computed. It is optional
    (--cv-group-a / --cv-group-b); without it every value is NaN."""
    return any(not np.isnan(r["cv"]) for r in results)


def write_csv(results, path):
    cols = ["frame", "status", "volume", "drug_score", "n_alpha", "total_sasa",
            "apolar_sasa", "hydrophobicity", "overlap", "dist", "cryptic_sasa",
            "n_pockets", "other_volume", "rg", "rmsd", "rmsd_ownref",
            "frac_helix", "frac_sheet"]
    header = ("frame,status,volume_A3,drug_score,n_alpha_spheres,"
              "pocket_total_sasa,pocket_apolar_sasa,hydrophobicity,"
              "lining_overlap,centroid_dist_A,cryptic_sasa_A2,"
              "n_pockets_total,noncryptic_volume_A3,rg_A,rmsd_A,"
              "rmsd_ownref_A,frac_helix,frac_sheet")
    # The cv_A column is written only when a collective variable was asked
    # for. It used to be written always, as a column of "nan" in every row.
    if has_cv(results):
        cols.append("cv")
        header += ",cv_A"
    with open(path, "w") as fh:
        fh.write(header + "\n")
        for r in results:
            fh.write(",".join(
                f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c])
                for c in cols) + "\n")


def write_rmsf(struct, path):
    """Per-residue RMSF, for the supplementary flexibility figure."""
    with open(path, "w") as fh:
        fh.write("resSeq,rmsf_A\n")
        for r, v in zip(struct["rmsf_resseq"], struct["rmsf"]):
            fh.write(f"{int(r)},{v:.3f}\n")


def write_persistence(results, cryptic, path):
    """Fraction of frames in which each residue lines the cryptic pocket.

    Descriptive, NOT a validation of the cryptic prediction: the pocket was
    selected by overlap with those residues, so they are guaranteed to score
    highly. Its value is in showing which OTHER residues join the pocket when
    it opens.
    """
    counts, n = {}, len(results)
    for r in results:
        for rid in r.get("lining", []):
            counts[rid] = counts.get(rid, 0) + 1
    with open(path, "w") as fh:
        fh.write("resSeq,frames_lining,fraction,is_cryptic_site\n")
        for rid in sorted(counts, key=lambda k: -counts[k]):
            fh.write(f"{rid},{counts[rid]},{counts[rid] / n:.4f},"
                     f"{int(rid in cryptic)}\n")
    return counts


# ===========================================================================
# statistics
# ===========================================================================
def summarise(results):
    """Volume statistics over the whole ensemble. Closed frames count as 0."""
    status = np.array([r["status"] for r in results])
    vol = np.array([r["volume"] for r in results], dtype=float)
    ok = ~np.isin(status, ["fpocket_failed", "no_output"])
    vol, status = vol[ok], status[ok]
    openmask = status == "open"
    openv = vol[openmask]
    n = vol.size

    s = {
        "n_frames": int(n),
        "n_failed": int((~ok).sum()),
        "n_open": int(openmask.sum()),
        "open_fraction": float(openmask.mean()) if n else np.nan,
        # Mean over ALL frames, closed counted as zero volume. This is the
        # headline quantity: it folds together how often the pocket opens and
        # how large it is when open.
        "mean_volume_all": float(vol.mean()) if n else np.nan,
        "sem_volume_all": float(vol.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan,
        "mean_volume_open": float(openv.mean()) if openv.size else np.nan,
        "sem_volume_open": (float(openv.std(ddof=1) / np.sqrt(openv.size))
                            if openv.size > 1 else np.nan),
        "median_volume_open": float(np.median(openv)) if openv.size else np.nan,
        "p95_volume_open": float(np.percentile(openv, 95)) if openv.size else np.nan,
        "max_volume": float(openv.max()) if openv.size else np.nan,
        "mean_drug_open": float(np.nanmean([r["drug_score"] for r in results
                                            if r["status"] == "open"]))
                          if openmask.any() else np.nan,
        "frac_druggable": (float(np.nanmean(
            [r["drug_score"] > 0.5 for r in results if r["status"] == "open"]))
            if openmask.any() else np.nan),
        "mean_cryptic_sasa": float(np.mean([r["cryptic_sasa"] for r in results])),
        # --- specificity control -------------------------------------------
        "mean_n_pockets": float(np.mean([r["n_pockets"] for r in results])),
        "mean_noncryptic_volume": float(np.mean([r["other_volume"]
                                                 for r in results])),
        "sem_noncryptic_volume": float(np.std([r["other_volume"]
                                               for r in results], ddof=1)
                                       / np.sqrt(len(results)))
                                 if len(results) > 1 else np.nan,
        # --- global integrity controls --------------------------------------
        "mean_rg": float(np.mean([r["rg"] for r in results])),
        "std_rg": float(np.std([r["rg"] for r in results], ddof=1))
                  if len(results) > 1 else np.nan,
        "mean_rmsd": float(np.mean([r["rmsd"] for r in results])),
        "mean_frac_helix": float(np.nanmean([r["frac_helix"] for r in results])),
        "mean_frac_sheet": float(np.nanmean([r["frac_sheet"] for r in results])),
        "mean_cv": (float(np.nanmean([r["cv"] for r in results]))
                    if has_cv(results) else np.nan),
        "_vol_all": vol,
        "_vol_open": openv,
        "_other": np.array([r["other_volume"] for r in results], dtype=float),
        "_rg": np.array([r["rg"] for r in results], dtype=float),
        "_cv": np.array([r["cv"] for r in results], dtype=float),
    }
    return s


def histogram(values, width=46, bins=12):
    if values.size == 0:
        return ["    (no open frames)"]
    counts, edges = np.histogram(values, bins=bins)
    top = counts.max() if counts.max() else 1
    return [f"    {lo:7.0f}-{hi:7.0f} | {'#' * int(width * c / top)} {c}"
            for c, lo, hi in zip(counts, edges[:-1], edges[1:])]


def compare(wt, mut, outdir):
    """Mutant vs wild type. Frames are independent, so plain two-sample tests
    are valid without correlation-time corrections."""
    dV = mut["mean_volume_all"] - wt["mean_volume_all"]
    fold = (mut["mean_volume_all"] / wt["mean_volume_all"]
            if wt["mean_volume_all"] > 0 else np.inf)
    d_open = mut["open_fraction"] - wt["open_fraction"]

    out = {"delta_mean_volume_A3": dV, "fold_change_volume": fold,
           "delta_open_fraction": d_open,
           # Specificity: the cryptic pocket should move while everything else
           # stays put. A comparable shift here means the mutation loosened the
           # whole surface rather than opening this site.
           "delta_noncryptic_volume_A3": (mut["mean_noncryptic_volume"]
                                          - wt["mean_noncryptic_volume"]),
           "specificity_ratio": (abs(dV) / abs(mut["mean_noncryptic_volume"]
                                               - wt["mean_noncryptic_volume"])
                                 if abs(mut["mean_noncryptic_volume"]
                                        - wt["mean_noncryptic_volume"]) > 1e-6
                                 else np.inf),
           # Integrity: these should be ~0. A large shift means the fold moved.
           "delta_rg_A": mut["mean_rg"] - wt["mean_rg"],
           "delta_frac_helix": mut["mean_frac_helix"] - wt["mean_frac_helix"],
           "delta_frac_sheet": mut["mean_frac_sheet"] - wt["mean_frac_sheet"],
           "delta_cv_A": mut["mean_cv"] - wt["mean_cv"]}

    try:
        from scipy import stats
        u = stats.mannwhitneyu(mut["_vol_all"], wt["_vol_all"],
                               alternative="greater")
        ks = stats.ks_2samp(mut["_vol_all"], wt["_vol_all"])
        # Cliff's delta from the Mann-Whitney U statistic: effect size that does
        # not assume normality, which these skewed volume distributions are not.
        n1, n2 = mut["_vol_all"].size, wt["_vol_all"].size
        cliffs = 2.0 * u.statistic / (n1 * n2) - 1.0
        out.update({"mannwhitney_U": float(u.statistic),
                    "mannwhitney_p_greater": float(u.pvalue),
                    "ks_statistic": float(ks.statistic),
                    "ks_p": float(ks.pvalue),
                    "cliffs_delta": float(cliffs)})
    except ImportError:
        print("  (scipy unavailable -- statistical tests skipped)")
    return out


def make_plot(wt, mut, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print(f"  (matplotlib unavailable -- no plot written; add it to the "
              f"container to enable {path.name})")
        return False

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))

    hi = max(mut["_vol_all"].max(initial=0), wt["_vol_all"].max(initial=0), 1.0)
    bins = np.linspace(0, hi * 1.05, 36)
    ax[0].hist(wt["_vol_all"], bins=bins, alpha=0.65, label="wild type",
               color="#2E7D8C", edgecolor="none")
    ax[0].hist(mut["_vol_all"], bins=bins, alpha=0.65, label="mutant",
               color="#D97D28", edgecolor="none")
    ax[0].set_xlabel("cryptic pocket volume ($\\AA^3$)")
    ax[0].set_ylabel("frames")
    ax[0].set_title("Volume distribution (closed frames at 0)")
    ax[0].legend(frameon=False)

    labels = ["wild type", "mutant"]
    openf = [100 * wt["open_fraction"], 100 * mut["open_fraction"]]
    meanv = [wt["mean_volume_all"], mut["mean_volume_all"]]
    x = np.arange(2)
    b = ax[1].bar(x, openf, color=["#2E7D8C", "#D97D28"], width=0.55)
    ax[1].set_xticks(x); ax[1].set_xticklabels(labels)
    ax[1].set_ylabel("frames with pocket open (%)")
    ax[1].set_title("Open fraction")
    for rect, o, m in zip(b, openf, meanv):
        ax[1].text(rect.get_x() + rect.get_width() / 2, o,
                   f"{o:.1f}%\n$\\langle V\\rangle$={m:.0f} $\\AA^3$",
                   ha="center", va="bottom", fontsize=9)
    ax[1].set_ylim(0, max(openf) * 1.35 + 1)

    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return True


# ===========================================================================
def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutant-top", required=True)
    ap.add_argument("--mutant-dcd", required=True)
    ap.add_argument("--wt-top", help="wild-type topology (enables comparison)")
    ap.add_argument("--wt-dcd", help="wild-type trajectory")
    ap.add_argument("--residues", type=int, nargs="*", default=None,
                    metavar="RESID",
                    help="cryptic residue numbers AS THEY APPEAR IN the aSAM "
                         "topology (aSAM renumbers from 0). Omit this and use "
                         "--residues-json/--source-pdb to map automatically.")
    ap.add_argument("--residues-json",
                    help="<PDB>_manifest.json (PREFERRED -- gives the residues "
                         "actually mutated) or <PDB>_<chain>_cryptic.json "
                         "(top-N by score, which differs from the mutated set "
                         "whenever the run skipped a residue). Numbering is "
                         "mapped to aSAM's automatically.")
    ap.add_argument("--source-pdb",
                    help="the WILD-TYPE single-chain PDB from Stage 2 (e.g. "
                         "1jwp.pdb) -- its residue names match the Stage 3 JSON. "
                         "Required with --residues-json.")
    ap.add_argument("--force-mapping", action="store_true",
                    help="continue even if mapped residue identities disagree "
                         "with the cryptic prediction (not recommended)")
    ap.add_argument("--cv-group-a", type=int, nargs="*", default=None,
                    metavar="RESID",
                    help="optional collective variable: residues (aSAM "
                         "numbering) forming the first group. The distance "
                         "between the two group centroids is reported, so the "
                         "generative ensemble can be compared against a "
                         "published MD collective variable.")
    ap.add_argument("--cv-group-b", type=int, nargs="*", default=None,
                    metavar="RESID", help="second CV residue group")
    ap.add_argument("--outdir", default="pocket_analysis")
    ap.add_argument("--chain", default="A", help="chain id in the aSAM PDB")
    ap.add_argument("--engine-label", default="aSAM", metavar="NAME",
                    help="program that generated the ensembles, used ONLY in the "
                         "wording of what is printed (default: aSAM, which leaves "
                         "every message as it has always been). No number depends "
                         "on it")
    ap.add_argument("--stride", type=int, default=1,
                    help="use every Nth frame (try 50 for a quick test)")
    ap.add_argument("--min-overlap", type=int, default=2,
                    help="min cryptic residues lining the pocket (default 2)")
    ap.add_argument("--max-dist", type=float, default=12.0,
                    help="max Angstrom from pocket centroid to cryptic-site "
                         "centroid (default 12)")
    ap.add_argument("--min-explicit", type=int, default=2,
                    help="fpocket -u: how many of an alpha sphere's four "
                         "contact atoms must belong to the cryptic residues. "
                         "fpocket's own default is 4 (all four), which returns "
                         "no pocket at all for a site of five residues. Keep "
                         "one value across every run you compare: it changes "
                         "the absolute volume. (default 2)")
    ap.add_argument("--no-specificity", action="store_true",
                    help="skip the unguided pass that yields the non-cryptic "
                         "pocket volume. Halves the runtime and loses the "
                         "control that separates a site-specific opening from "
                         "a general loosening of the surface.")
    ap.add_argument("--no-guided", action="store_true",
                    help="do not pass -P to fpocket (for builds without it)")
    ap.add_argument("--rmsd-reference", choices=["input", "first-wt-frame"],
                    default="input",
                    help="What backbone RMSD is measured from. 'input' (default) "
                         "is the structure given as --source-pdb, i.e. the chain "
                         "the ensembles were generated from. 'first-wt-frame' is "
                         "the first generated wild-type conformation, which is "
                         "what earlier versions used.")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--keep-frames", action="store_true",
                    help="Keep every frame as a PDB, with fpocket's output for "
                         "it (pocket spheres, per-pocket atoms, info file), in "
                         "<outdir>/frames/<ensemble>/, so individual frames can "
                         "be opened and inspected. Off by default: for two "
                         "2000-frame ensembles this is several gigabytes.")
    ap.add_argument("--fpocket", default="fpocket")
    args = ap.parse_args()

    if not shutil.which(args.fpocket):
        sys.exit(f"ERROR: '{args.fpocket}' not on PATH.")
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    # Residues: given directly in aSAM numbering, or mapped from the pipeline's
    # Stage 3 output, which uses the original PDB numbering.
    if args.residues_json:
        if not args.source_pdb:
            sys.exit("ERROR: --residues-json requires --source-pdb "
                     "(the structure handed to aSAM).")
        args.residues = map_pdb_to_asam_resids(args.residues_json,
                                               args.source_pdb, args.chain,
                                               force=args.force_mapping,
                                               engine=args.engine_label)
    if not args.residues:
        sys.exit("ERROR: supply --residues, or --residues-json with --source-pdb.")

    cryptic_set = set(args.residues)

    # One common reference for the backbone-RMSD control, so the mutant and
    # wild-type values are on the same scale -- and that reference is the
    # INPUT STRUCTURE, the chain the ensembles were generated from.
    #
    # It used to be the "wild-type topology", wt_ensemble.top.pdb. That file
    # is not the input: aSAM writes it from the first conformation it
    # generates (2.6 A of C-alpha RMSD from the input in the deposited
    # example). Backbone RMSD was therefore being measured from an arbitrary
    # generated frame, and that frame sat in its own distribution at exactly
    # zero. --rmsd-reference first-wt-frame restores the old definition, for
    # comparison with numbers produced before this was corrected.
    ref, ref_label = None, "each ensemble's own first frame"
    if args.rmsd_reference == "input" and args.source_pdb \
            and Path(args.source_pdb).is_file():
        try:
            candidate = md.load(args.source_pdb)
            paired_backbone(md.load(args.mutant_top).top, candidate.top)
            ref, ref_label = candidate, f"input structure ({Path(args.source_pdb).name})"
        except Exception as exc:
            print(f"  WARNING: {args.source_pdb} cannot serve as the RMSD "
                  f"reference ({exc}); falling back to the first wild-type frame.")
    if ref is None and args.wt_top and Path(args.wt_top).is_file():
        try:
            ref = md.load(args.wt_top)
            ref_label = f"first wild-type frame ({Path(args.wt_top).name})"
        except Exception as exc:
            print(f"  (could not load {args.wt_top} as an RMSD reference: {exc})")
    print(f"Backbone-RMSD reference: {ref_label}")

    mut_res, mut_struct = analyse_ensemble("mutant", args.mutant_top,
                                           args.mutant_dcd, args.residues,
                                           args, args.chain, ref=ref)
    write_csv(mut_res, outdir / "mutant_pocket.csv")
    write_rmsf(mut_struct, outdir / "mutant_rmsf.csv")
    write_persistence(mut_res, cryptic_set, outdir / "mutant_persistence.csv")
    mut = summarise(mut_res)

    wt = None
    if args.wt_top and args.wt_dcd:
        wt_res, wt_struct = analyse_ensemble("wild type", args.wt_top,
                                             args.wt_dcd, args.residues,
                                             args, args.chain, ref=ref)
        write_csv(wt_res, outdir / "wildtype_pocket.csv")
        write_rmsf(wt_struct, outdir / "wildtype_rmsf.csv")
        write_persistence(wt_res, cryptic_set,
                          outdir / "wildtype_persistence.csv")
        wt = summarise(wt_res)

    # ---------------------------------------------------------------- report
    lines = []
    A = lines.append
    A("=" * 70)
    A(" CRYPTIC POCKET VOLUME  --  CryptiScan Stage 9")
    A("=" * 70)
    A(numbering_words(args.engine_label)["label"]
      + f"{', '.join(str(r) for r in sorted(args.residues))}")
    A(f" pocket definition                 : "
      f"{'fpocket -P (guided)' if not args.no_guided else 'unguided + matching'}")
    if not args.no_guided:
        A(f" fpocket -u (min explicit atoms)   : {args.min_explicit}"
          f"   (fpocket's own default of 4 returns nothing)")
    A(f" fpocket build                     : {_fpocket_version(args.fpocket)}")
    A(f" identification                    : >= {args.min_overlap} lining "
      f"residues and centroid within {args.max_dist:.0f} A")
    A("")

    def block(tag, s):
        A(f" {tag}")
        A(f"   frames analysed            : {s['n_frames']}"
          + (f"   ({s['n_failed']} fpocket failures excluded)"
             if s['n_failed'] else ""))
        A(f"   pocket open                : {s['n_open']}  "
          f"({100 * s['open_fraction']:.1f} %)")
        A(f"   mean volume, ALL frames    : {s['mean_volume_all']:.1f} "
          f"+/- {s['sem_volume_all']:.1f} A^3    <-- headline")
        A(f"   mean volume, open frames   : {s['mean_volume_open']:.1f} "
          f"+/- {s['sem_volume_open']:.1f} A^3")
        A(f"   median / 95th pct (open)   : {s['median_volume_open']:.1f} / "
          f"{s['p95_volume_open']:.1f} A^3")
        A(f"   largest pocket seen        : {s['max_volume']:.1f} A^3")
        A(f"   mean druggability (open)   : {s['mean_drug_open']:.3f}  "
          f"({100 * s['frac_druggable']:.0f} % of open frames > 0.5)")
        A(f"   cryptic-residue SASA       : {s['mean_cryptic_sasa']:.1f} A^2")
        A("   volume distribution (open frames, A^3)")
        lines.extend(histogram(s["_vol_open"]))
        A("   controls")
        A(f"     pockets per frame        : {s['mean_n_pockets']:.1f}")
        A(f"     non-cryptic pocket vol   : {s['mean_noncryptic_volume']:.1f} "
          f"+/- {s['sem_noncryptic_volume']:.1f} A^3")
        A(f"     radius of gyration       : {s['mean_rg']:.2f} "
          f"+/- {s['std_rg']:.2f} A")
        A(f"     backbone RMSD from input : {s['mean_rmsd']:.2f} A")
        A(f"     helix / sheet content    : {100 * s['mean_frac_helix']:.1f} % / "
          f"{100 * s['mean_frac_sheet']:.1f} %")
        if not np.isnan(s["mean_cv"]):
            A(f"     collective variable      : {s['mean_cv']:.2f} A")
        A("")

    if wt:
        block("WILD TYPE", wt)
    block("MUTANT", mut)

    comp = None
    if wt:
        comp = compare(wt, mut, outdir)
        A("-" * 70)
        A(" MUTANT vs WILD TYPE")
        A("-" * 70)
        A(f"   delta mean volume          : {comp['delta_mean_volume_A3']:+.1f} A^3")
        A(f"   fold change                : {comp['fold_change_volume']:.2f} x")
        A(f"   delta open fraction        : "
          f"{100 * comp['delta_open_fraction']:+.1f} percentage points")
        if "mannwhitney_p_greater" in comp:
            A(f"   Mann-Whitney U (mut>wt)    : p = "
              f"{comp['mannwhitney_p_greater']:.3e}")
            A(f"   Kolmogorov-Smirnov         : D = {comp['ks_statistic']:.3f}, "
              f"p = {comp['ks_p']:.3e}")
            A(f"   Cliff's delta (effect size): {comp['cliffs_delta']:+.3f}")
            A("")
            A("   Frames are independent samples, so these two-sample tests")
            A("   apply directly -- no block averaging or correlation-time")
            A("   correction is needed, unlike a molecular-dynamics trajectory.")
        A("")
        A("   SPECIFICITY  (did only the cryptic pocket change?)")
        A(f"     delta non-cryptic volume : "
          f"{comp['delta_noncryptic_volume_A3']:+.1f} A^3")
        A(f"     specificity ratio        : "
          f"{comp['specificity_ratio']:.1f} x   "
          f"(cryptic change / background change)")
        A("                                There is no accepted threshold for this")
        A("                                ratio; compare it between runs.")
        A("")
        A("   FOLD INTEGRITY  (is the mutant still folded?)")
        A(f"     delta radius of gyration : {comp['delta_rg_A']:+.2f} A")
        A(f"     delta helix content      : "
          f"{100 * comp['delta_frac_helix']:+.1f} pp")
        A(f"     delta sheet content      : "
          f"{100 * comp['delta_frac_sheet']:+.1f} pp")
        A("     These should all be near zero. A large shift means the")
        A("     substitutions perturbed the fold, and the volume change")
        A("     may be local unfolding rather than a genuine cavity.")
        if not np.isnan(comp["delta_cv_A"]):
            A("")
            A(f"   COLLECTIVE VARIABLE")
            A(f"     delta CV                 : {comp['delta_cv_A']:+.2f} A")
        A("")
        A("   NOTE: open fractions from a generative model are Boltzmann-")
        A("   weighted only insofar as the model reproduces its training")
        A("   distribution. Report these as a relative mutant-vs-wild-type")
        A("   comparison, not as thermodynamic populations.")
    else:
        A("-" * 70)
        A(" No wild-type ensemble supplied, so there is no reference. A volume")
        A(f" on its own carries no meaning -- rerun {args.engine_label} on the pre-mutation")
        A(" structure and pass --wt-top/--wt-dcd.")
    A("=" * 70)

    report = "\n".join(lines)
    print("\n" + report)
    (outdir / "pocket_report.txt").write_text(report + "\n")

    payload = {"cryptic_residues": sorted(args.residues),
               "guided": not args.no_guided,
               "fpocket_min_explicit_u": args.min_explicit,
               "fpocket_version": _fpocket_version(args.fpocket),
               "rmsd_reference": ref_label,
               "min_overlap": args.min_overlap, "max_dist_A": args.max_dist,
               "mutant": {k: v for k, v in mut.items() if not k.startswith("_")}}
    if wt:
        payload["wildtype"] = {k: v for k, v in wt.items() if not k.startswith("_")}
        payload["comparison"] = comp
    (outdir / "pocket_summary.json").write_text(
        json.dumps(json_safe(payload), indent=2, allow_nan=False))

    if wt:
        make_plot(wt, mut, outdir / "pocket_volume_comparison.png")

    print(f"\nWritten to {outdir}/:")
    print("   mutant_pocket.csv          per-frame volume, controls, structure")
    print("   mutant_rmsf.csv            per-residue flexibility")
    print("   mutant_persistence.csv     residues lining the pocket, by frequency")
    if wt:
        print("   wildtype_pocket.csv        per-frame, reference ensemble")
        print("   wildtype_rmsf.csv          per-residue flexibility")
        print("   wildtype_persistence.csv   pocket lining, reference")
        print("   pocket_volume_comparison.png")
    print("   pocket_report.txt          the text above")
    print("   pocket_summary.json        machine-readable, for batch screening")


if __name__ == "__main__":
    main()
