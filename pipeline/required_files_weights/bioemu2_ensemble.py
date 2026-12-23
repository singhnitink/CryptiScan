#!/usr/bin/env python3
"""BioEmu2 ensemble stage for CryptiScan (Stages 7 and 8 of the BioEmu2 image).

Generates a conformational ensemble for ONE protein chain with BioEmu2 and
writes it in the convention the rest of the pipeline already reads:

    <prefix>.top.pdb     first kept frame; chain A, residues numbered from 0
    <prefix>.traj.dcd    every kept frame
    <prefix>_bioemu2/    BioEmu2's own output, untouched (samples.xtc,
                         topology.cif, physicality.json, system.yaml), the
                         alignment that was used, and sampling.json

Run it with the interpreter of the image's "bioemu" environment:

    /opt/conda/envs/bioemu/bin/python3 bioemu2_ensemble.py sample \
        --pdb protein.pdb --chain A --out ensemble_output \
        --start structure --lag-ns 1000 -n 2000 -b 32 --seed 20261218

WHERE AN ENSEMBLE STARTS. BioEmu2 makes ensembles in two ways, and --start
chooses between them:

  structure (the default)   BioEmu2 is given the coordinates in --pdb and a
      time lag, and each frame is one independent sample of where THAT
      structure could be after the lag ("propagation"). This is the
      counterpart of what aSAM does with its input structure: the ensemble is
      anchored to it. Nothing is simulated. The lag is a conditioning input
      the model was trained with on pairs of molecular-dynamics frames a
      known time apart; it sets how far from the start the samples may
      spread. BioEmu2's authors recommend 1 to 1000 ns. The structure must
      hold every heavy atom (complete_structure.py rebuilds missing ones).

  sequence   BioEmu2 is given the sequence and an alignment and nothing else
      ("equilibrium sampling"). The coordinates in --pdb are then read only
      for the residue order and the disulfides.

Measured on the 2WGB example, 64 frames each: from the structure at 1000 ns
the frames sit a median 2.6 A (C-alpha) from it, with or without an
alignment. From the sequence alone no frame came within 15 A; from the
sequence with an 8,455-sequence alignment, a median 5.5 A.

Three things here are easy to get wrong, and each fails silently if it is:

RESIDUE NUMBERING. BioEmu2 numbers residues from 1. Stage 10
(cryptic_pocket_analysis.py) looks the cryptic residues up by their 0-based
position in the chain, which is what aSAM writes. A topology passed through
with BioEmu2's numbering would be measured one residue off, with no error.
So the topology written here is renumbered from 0, and before that the
residue names BioEmu2 built are compared, position by position, with the
chain that was read. The chain is read by the SAME walk Stage 10 uses
(ATOM records, in file order, keyed on residue number and insertion code).

DISULFIDES. BioEmu2's physicality check treats two sulfur atoms at bonding
distance as a violation unless the bond is declared in the system. Frames
that fail the check are dropped, so an undeclared disulfide could remove
every frame of a protein that has one. SG-SG pairs within 2.5 A in the input
are therefore declared as bonds.

THE FOLD. With --start sequence nothing but the model ties an ensemble to
the structure it stands for, and without an alignment the model did not
reproduce the 2WGB fold at all, while every frame still passed the
physicality check. Such an ensemble is well-formed and wrong, and a pocket
measured on it describes some other protein. Every run, from either start,
therefore reports how close the ensemble comes to the input (C-alpha RMSD
after superposition), and --fold-check-max turns "no frame comes close" into
exit status 4.

No network access is made by this script or by the BioEmu2 calls it uses:
the checkpoint is loaded from a local path, and the alignment is either one
row (the sequence itself) or a local A3M file.

Exit status of `sample`: 0 written; 3 no frame passed the physicality check
(nothing to analyze); 4 written in full, but no frame is within
--fold-check-max of the input structure.

Subcommands:
    check     CPU only. Read a chain, build the BioEmu2 system, confirm the
              residues BioEmu2 would generate match the input and, for
              --start structure, that every atom it needs is there. No model.
    selftest  GPU. One frame of a 10-residue peptide through the real model,
              sampled from its sequence and then propagated from that frame.
    sample    GPU. The ensemble.
"""

import argparse
import json
import math
import os
import sys
import time
from collections import Counter
from pathlib import Path

ENGINE = "BioEmu2"
OUT_CHAIN = "A"                 # the chain letter aSAM writes, whatever was selected
DISULFIDE_MAX_A = 2.5           # SG-SG distance that counts as a disulfide
SELFTEST_SEQUENCE = "GYDPETGTWG"   # chignolin CLN025, BioEmu2's own smallest example
DEFAULT_CHECKPOINT = "/opt/bioemu2_weights/bioemu2-preview/checkpoint.ckpt"
VERSION_FILE = "/opt/pipeline/BIOEMU2_VERSION.txt"
PHYSICALITY_MODES = ("high_quality", "high_quality_per_residue", "no_violations", "no_filter")
PHYSICALITY_CHUNK = 32          # frames checked at a time; bounds memory
STARTS = ("structure", "sequence")
DEFAULT_LAG_NS = 1000.0         # the top of the range BioEmu2's authors recommend
LAG_RANGE_NS = (1.0, 1000.0)    # "the range the model mostly saw during training"
PEPTIDE_BOND_MAX_A = 2.0        # a C-N distance beyond this is a chain break
STERIC_OVERLAP_A = 2.5          # unbonded heavy atoms are never this close
EXIT_NO_FRAMES = 3              # nothing passed the physicality check
EXIT_FOLD_CHECK = 4             # written in full, but no frame resembles the input

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


class InputError(Exception):
    """Something about the input makes the requested run impossible."""


def log(msg):
    print(msg, flush=True)


# ===========================================================================
# Pure helpers. Standard library only, so tests/run_tests.sh can exercise them
# without BioEmu2, torch, numpy or mdtraj.
# ===========================================================================
def read_chain(pdb_path, chain):
    """Residues of one chain, in file order.

    The walk is deliberately identical to map_pdb_to_asam_resids() in
    cryptic_pocket_analysis.py: ATOM records only, the chain letter or a blank
    one, residues keyed on (number, insertion code) so 100, 100A and 100B stay
    three residues. Position i here is position i there. If the two ever
    disagreed, Stage 10 would measure the wrong residues.

    Returns a list of {"resseq", "icode", "name", "atoms": {name: (x, y, z)}}.
    """
    order, index = [], {}
    with open(pdb_path) as fh:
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
            key = (rid, line[26].strip())
            if key not in index:
                index[key] = len(order)
                order.append({"resseq": rid, "icode": key[1],
                              "name": line[17:20].strip(), "atoms": {}})
            atoms = order[index[key]]["atoms"]
            name = line[12:16].strip()
            if name and name not in atoms and len(line) >= 54:   # first altloc wins
                try:
                    atoms[name] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                except ValueError:
                    pass
    if not order:
        raise InputError(f"no ATOM records for chain '{chain}' in {pdb_path}")
    return order


def sequence_of(residues):
    """One-letter sequence. Refuses anything but the 20 standard residues,
    naming them, instead of letting BioEmu2 model an 'X'."""
    bad = [f"{r['name']}{r['resseq']}{r['icode']}" for r in residues
           if r["name"] not in THREE_TO_ONE]
    if bad:
        shown = ", ".join(bad[:8]) + (" ..." if len(bad) > 8 else "")
        raise InputError(f"{len(bad)} non-standard residue(s) cannot be given to BioEmu2: {shown}")
    return "".join(THREE_TO_ONE[r["name"]] for r in residues)


def find_disulfides(residues, cutoff=DISULFIDE_MAX_A):
    """0-based position pairs (i, j), i < j, of cysteines whose SG atoms lie
    within `cutoff` angstrom. Each cysteine is used at most once, closest
    partner first, so three sulfurs near each other cannot make two bonds
    through one atom."""
    sg = [(i, r["atoms"]["SG"]) for i, r in enumerate(residues)
          if r["name"] == "CYS" and "SG" in r["atoms"]]
    candidates = []
    for a in range(len(sg)):
        for b in range(a + 1, len(sg)):
            d = math.dist(sg[a][1], sg[b][1])
            if d <= cutoff:
                candidates.append((d, sg[a][0], sg[b][0]))
    used, pairs = set(), []
    for _, i, j in sorted(candidates):
        if i not in used and j not in used:
            used.update((i, j))
            pairs.append((i, j))
    return sorted(pairs)


def steric_overlaps(residues, disulfides=(), cutoff=STERIC_OVERLAP_A):
    """[(distance, i, atom_i, j, atom_j)], closest first: heavy atoms closer
    than `cutoff` that belong to residues at least two apart along the chain.

    Nothing unbonded sits that close in a real structure (the shortest
    hydrogen-bonded N...O pairs are about 2.7 A), so each pair is a place
    where the structure is strained. It matters for a start from the
    structure: a side chain that was rebuilt and not relaxed can sit inside
    its neighbour, and then one ensemble starts strained and the one it is
    compared with does not. Residues next to each other are skipped (atoms
    two bonds apart across the peptide bond are closer than this in every
    structure), and so is the S-S bond of a declared disulfide.
    """
    heavy = []
    for r in residues:
        heavy.append([(n, xyz) for n, xyz in r["atoms"].items()
                      if not n.lstrip("0123456789").startswith("H")])
    anchor = [r["atoms"].get("CA") or (atoms[0][1] if atoms else None)
              for r, atoms in zip(residues, heavy)]
    bonded = {(min(i, j), max(i, j)) for i, j in disulfides}
    reach = cutoff + 20.0           # no residue reaches 10 A from its CA
    found = []
    for i in range(len(residues)):
        for j in range(i + 2, len(residues)):
            if anchor[i] is None or anchor[j] is None or math.dist(anchor[i], anchor[j]) > reach:
                continue
            for name_i, a in heavy[i]:
                for name_j, b in heavy[j]:
                    if (i, j) in bonded and name_i == name_j == "SG":
                        continue
                    distance = math.dist(a, b)
                    if distance < cutoff:
                        found.append((round(distance, 2), i, name_i, j, name_j))
    return sorted(found)


def overlap_record(residues, disulfides=()):
    """steric_overlaps() as it is logged and written to sampling.json."""
    found = steric_overlaps(residues, disulfides)
    record = {"cutoff_A": STERIC_OVERLAP_A, "pairs": len(found), "closest_A": None, "closest": None}
    if found:
        distance, i, name_i, j, name_j = found[0]
        record["closest_A"] = distance
        record["closest"] = (f"{residue_label(residues[i])} {name_i} - "
                             f"{residue_label(residues[j])} {name_j}")
    return record


def residue_label(residue):
    """A residue as the INPUT file names it: SER136, or ASN100A with an
    insertion code. Not a position in the chain."""
    return f"{residue['name']}{residue['resseq']}{residue['icode']}".strip()


def chain_breaks(residues, max_cn=PEPTIDE_BOND_MAX_A):
    """[(i, distance)]: residue i's C is farther than a peptide bond from the N
    of residue i+1. BioEmu2 is told the chain is continuous, as aSAM is, so at
    such a place a structure it starts from holds a bond the model must close.

    i is a POSITION in the chain, from 0, which is also the residue number in
    the ensemble files. It is not the number the residue has in the input."""
    out = []
    for i in range(len(residues) - 1):
        c, n = residues[i]["atoms"].get("C"), residues[i + 1]["atoms"].get("N")
        if c is not None and n is not None and math.dist(c, n) > max_cn:
            out.append((i, round(math.dist(c, n), 2)))
    return out


def starting_coordinates(residues, atom_names):
    """The input's coordinates in the atom order BioEmu2 uses.

    `atom_names[i]` lists, in order, the atoms BioEmu2's topology holds for
    residue i: every heavy atom of the residue, and no terminal OXT. An input
    atom BioEmu2 does not model is ignored. An atom BioEmu2 needs and the
    input lacks is an error that names it: BioEmu2 cannot start from an
    incomplete structure and does not fill atoms in, and a guessed coordinate
    would be a silent change to the starting point."""
    if len(atom_names) != len(residues):
        raise InputError(f"BioEmu2 built {len(atom_names)} residues, "
                         f"the starting structure has {len(residues)}")
    xyz, missing = [], []
    for res, names in zip(residues, atom_names):
        lacking = [name for name in names if name not in res["atoms"]]
        if lacking:
            missing.append(f"{res['name']}{res['resseq']}{res['icode']} ({' '.join(lacking)})")
        xyz.extend(res["atoms"].get(name) for name in names)
    if missing:
        shown = "; ".join(missing[:6]) + (" ..." if len(missing) > 6 else "")
        raise InputError(
            f"the starting structure lacks heavy atoms in {len(missing)} residue(s): {shown}. "
            f"BioEmu2 can only start from a complete structure. Rebuild the missing atoms "
            f"first (complete_structure.py does), or use --start sequence.")
    return xyz


def single_sequence_a3m(sequence):
    """An alignment of depth one: the sequence, and nothing else."""
    return f">query\n{sequence}\n"


def a3m_records(text):
    """[(header, row), ...] of an A3M. Rows may be wrapped. Lines before the
    first '>' (ColabFold writes '#<length>\\t<count>') and the NUL bytes that
    separate blocks in a raw ColabFold reply are dropped."""
    records, header, chunks = [], None, []
    for raw in text.replace("\x00", "").splitlines():
        line = raw.strip()
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line, []
        elif header is not None and line:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def aligned_length(row):
    """Columns a row occupies in the query's frame: lower-case letters are
    insertions and occupy none."""
    return sum(1 for c in row if not c.islower())


def retarget_a3m(text, sequence, max_substitutions=0):
    """The alignment with its QUERY ROW replaced by `sequence`.

    This is how one wild-type alignment serves both ensembles: the mutant
    differs from the wild type by a few substitutions and no insertions or
    deletions, so every other row keeps its meaning and only row 0 changes.
    Using one alignment for both keeps the substitutions the only difference
    between the two runs.

    Refuses, rather than guesses, when the file is not an alignment of this
    chain: a different length, a query row holding gaps or insertions, a row
    of the wrong width, or more differing positions than `max_substitutions`.

    Returns (a3m_text, [0-based positions that were changed], depth).
    """
    records = a3m_records(text)
    if not records:
        raise InputError("the alignment file holds no sequences")
    query_header, query_row = records[0]
    if any(c.islower() or c in "-." for c in query_row):
        raise InputError("the first row of the alignment must be the ungapped query sequence")
    query = query_row.upper()
    if len(query) != len(sequence):
        raise InputError(f"the alignment's query has {len(query)} residues but the chain "
                         f"has {len(sequence)}; it is not an alignment of this chain")
    changed = [i for i, (a, b) in enumerate(zip(query, sequence)) if a != b]
    if len(changed) > max_substitutions:
        shown = ", ".join(f"{query[i]}{i + 1}{sequence[i]}" for i in changed[:6])
        raise InputError(
            f"the alignment's query differs from the chain at {len(changed)} position(s) "
            f"({shown}{' ...' if len(changed) > 6 else ''}); at most {max_substitutions} "
            f"expected. The file must be an alignment of the WILD-TYPE chain as it "
            f"enters the pipeline (same residues, same order).")
    for n, (header, row) in enumerate(records[1:], start=2):
        if aligned_length(row) != len(query):
            raise InputError(f"row {n} of the alignment ({header[:40]}) spans "
                             f"{aligned_length(row)} columns, not {len(query)}")
    lines = [query_header, sequence]
    for header, row in records[1:]:
        lines += [header, row]
    return "\n".join(lines) + "\n", changed, len(records)


def make_alignment(msa, sequence, max_substitutions=0):
    """(a3m_text, info) for `msa`, which is 'single' or a path to an A3M."""
    if msa == "single":
        return single_sequence_a3m(sequence), {"mode": "single", "depth": 1,
                                               "query_substitutions": []}
    path = Path(msa)
    if not path.is_file():
        raise InputError(f"alignment file not found: {msa}")
    text, changed, depth = retarget_a3m(path.read_text(errors="replace"),
                                        sequence, max_substitutions)
    return text, {"mode": "file", "file": path.name, "depth": depth,
                  "query_substitutions": [i + 1 for i in changed]}


def first_mismatch(built, expected):
    """None if two residue-name lists agree, else a sentence saying where."""
    if len(built) != len(expected):
        return f"BioEmu2 built {len(built)} residues, the input chain has {len(expected)}"
    for i, (a, b) in enumerate(zip(built, expected)):
        if a != b:
            return f"position {i}: BioEmu2 built {a}, the input chain has {b}"
    return None


def read_version_file(path=VERSION_FILE):
    """KEY=VALUE lines written into the image at build time, or {}."""
    out = {}
    try:
        for line in Path(path).read_text().splitlines():
            if "=" in line and not line.startswith("#"):
                key, value = line.split("=", 1)
                out[key.strip()] = value.strip()
    except OSError:
        pass
    return out


# ===========================================================================
# BioEmu2. Everything below imports the heavy stack, inside the function that
# needs it.
# ===========================================================================
def import_bioemu2():
    try:
        import bioemu2
    except Exception as exc:                       # noqa: BLE001 - reported, then fatal
        hint = ("       Run this script with the bioemu environment's interpreter,\n"
                "       /opt/conda/envs/bioemu/bin/python3.")
        if isinstance(exc, OSError):
            # Importing BioEmu2 creates a kernel-cache directory and raises if
            # it cannot, which is what happens when $HOME is not writable.
            hint = ("       BioEmu2 creates a cache directory when it is imported, under\n"
                    "       $HOME/.cache unless XDG_CACHE_HOME says otherwise. Set\n"
                    "       XDG_CACHE_HOME to a directory that can be written to.")
        sys.exit(f"ERROR: BioEmu2 cannot be imported by {sys.executable}\n"
                 f"       ({type(exc).__name__}: {exc})\n{hint}")
    return bioemu2


def build_system(sequence, disulfides):
    """A one-chain BioEmu2 system, chain A, with its disulfides declared."""
    from bioemu2 import Atom, Bond, Protein, System
    bonds = [Bond(atom1=Atom(name="SG", res_name="CYS", res_id=i + 1, asym_id=OUT_CHAIN),
                  atom2=Atom(name="SG", res_name="CYS", res_id=j + 1, asym_id=OUT_CHAIN))
             for i, j in disulfides]
    return System([Protein(sequence=sequence, asym_ids=[OUT_CHAIN])], bonds=bonds)


def starting_frame(system, residues):
    """The input structure as the one-frame trajectory BioEmu2 propagates from."""
    import mdtraj
    import numpy as np
    topology = system.topology
    problem = first_mismatch([r.name for r in topology.residues], [r["name"] for r in residues])
    if problem:
        raise InputError(problem)
    xyz = starting_coordinates(residues, [[a.name for a in r.atoms] for r in topology.residues])
    return mdtraj.Trajectory(np.asarray(xyz, dtype=np.float32)[None] / 10.0, topology)   # A -> nm


def require_gpu():
    import torch
    if not torch.cuda.is_available():
        sys.exit("ERROR: BioEmu2 needs an NVIDIA GPU, and torch sees none.\n"
                 "       Start the container with --nv. The image's BioEmu2 build needs a\n"
                 "       driver new enough for its CUDA version (see BIOEMU2_VERSION.txt).\n"
                 f"       torch {torch.__version__}, built for CUDA {torch.version.cuda}.")
    return torch


def load_model(checkpoint, device, precision, matmul_precision):
    from bioemu2 import load_model as _load
    if not Path(checkpoint).is_file():
        sys.exit(f"ERROR: BioEmu2 checkpoint not found: {checkpoint}")
    if not Path(checkpoint).with_name("config.yaml").is_file():
        sys.exit(f"ERROR: config.yaml must sit beside the checkpoint: {Path(checkpoint).parent}")
    return _load(checkpoint_path=checkpoint, device=device, precision=precision,
                 matmul_precision=matmul_precision)


def physicality_report(trajectory, system, mode):
    """BioEmu2's own check, run a few frames at a time so that a 2000-frame
    ensemble does not have to fit in memory at once. Same call upstream makes."""
    import numpy as np
    from bioemu2.physicality import PhysicalityReport, normalize_physicality_mode
    from bioemu2.sampling import check_physicality, expected_extra_bonds_from_system

    mode = normalize_physicality_mode(mode)
    extra = expected_extra_bonds_from_system(system, trajectory.topology)
    passed = np.ones(trajectory.n_frames, dtype=bool)
    reasons, checked = [], False
    for start in range(0, trajectory.n_frames, PHYSICALITY_CHUNK):
        chunk = trajectory[start:start + PHYSICALITY_CHUNK]
        report = check_physicality(chunk, mode, expected_extra_bonds=extra)
        checked = bool(report.checked)
        passed[start:start + chunk.n_frames] = report.passed
        reasons.extend(report.reasons)
    return PhysicalityReport(passed=passed, reasons=reasons, mode=mode, checked=checked)


def rmsd_to_input(trajectory, residues):
    """C-alpha RMSD (angstrom) of every frame to the INPUT coordinates, after
    the best rigid superposition of each frame (Kabsch). Residues are paired
    by position, as everywhere else. Returns None when the comparison cannot
    be made honestly: an input residue without a CA, or a count mismatch."""
    import numpy as np
    reference = [r["atoms"].get("CA") for r in residues]
    if any(c is None for c in reference):
        return None
    ca = [a.index for a in trajectory.topology.atoms if a.name == "CA"]
    if len(ca) != len(reference):
        return None
    ref = np.asarray(reference, dtype=np.float64)
    ref -= ref.mean(axis=0)
    ref_norm = float((ref ** 2).sum())
    xyz = trajectory.xyz[:, ca, :].astype(np.float64) * 10.0      # nm -> angstrom
    out = np.empty(len(xyz))
    for k, frame in enumerate(xyz):
        mob = frame - frame.mean(axis=0)
        u, sv, vt = np.linalg.svd(mob.T @ ref)
        # A reflection would fit better than any rotation; forbid it.
        sign = 1.0 if np.linalg.det(u @ vt) > 0 else -1.0
        overlap = sv[0] + sv[1] + sign * sv[2]
        msd = (float((mob ** 2).sum()) + ref_norm - 2.0 * overlap) / len(ref)
        out[k] = np.sqrt(max(msd, 0.0))
    return out


def write_asam_convention(trajectory, keep, residues, prefix):
    """<prefix>.top.pdb and <prefix>.traj.dcd as aSAM writes them: one chain
    called A, residues numbered from 0 in chain order, heavy atoms only, the
    topology file holding the first frame. Returns the number of atoms."""
    top = trajectory.topology
    if top.n_chains != 1:
        sys.exit(f"ERROR: BioEmu2 returned {top.n_chains} chains; exactly one was requested.")
    problem = first_mismatch([r.name for r in top.residues], [r["name"] for r in residues])
    if problem:
        sys.exit("ERROR: the residues BioEmu2 generated do not match the input chain\n"
                 f"       ({problem}).\n"
                 "       Stage 10 maps residues by position, so this ensemble must not be\n"
                 "       analyzed. Nothing was written.")
    heavy = [a.index for a in top.atoms
             if a.element is None or a.element.symbol not in ("H", "D")]
    kept = trajectory[keep].atom_slice(heavy)
    for i, residue in enumerate(kept.topology.residues):
        residue.resSeq = i
    for chain in kept.topology.chains:
        chain.chain_id = OUT_CHAIN
    kept[0].save_pdb(f"{prefix}.top.pdb")
    kept.save_dcd(f"{prefix}.traj.dcd")
    return kept.n_atoms


def describe_input(args, label=""):
    """Read the chain and work out everything that needs no model."""
    residues = read_chain(args.pdb, args.chain)
    sequence = sequence_of(residues)
    disulfides = find_disulfides(residues)
    a3m, msa_info = make_alignment(args.msa, sequence, args.max_query_substitutions)
    tag = f"[{label}] " if label else ""
    log(f"{tag}{Path(args.pdb).name} chain {args.chain}: {len(residues)} residues "
        f"({residues[0]['name']}{residues[0]['resseq']} .. "
        f"{residues[-1]['name']}{residues[-1]['resseq']})")
    if disulfides:
        log(f"{tag}disulfides declared: " + ", ".join(
            f"CYS{residues[i]['resseq']}-CYS{residues[j]['resseq']}" for i, j in disulfides))
    else:
        log(f"{tag}disulfides declared: none")
    if msa_info["mode"] == "single":
        log(f"{tag}alignment: single sequence (depth 1)")
    else:
        note = (f", query row changed at {len(msa_info['query_substitutions'])} position(s)"
                if msa_info["query_substitutions"] else "")
        log(f"{tag}alignment: {msa_info['file']} (depth {msa_info['depth']}{note})")
    if args.start == "structure":
        log(f"{tag}start: the input structure, time lag {args.lag_ns:g} ns")
        if not LAG_RANGE_NS[0] <= args.lag_ns <= LAG_RANGE_NS[1]:
            log(f"{tag}NOTE: {args.lag_ns:g} ns is outside the {LAG_RANGE_NS[0]:g}-"
                f"{LAG_RANGE_NS[1]:g} ns range BioEmu2 was mostly trained on.")
        for i, distance in chain_breaks(residues):
            log(f"{tag}NOTE: chain break after {residue_label(residues[i])} of the input "
                f"(position {i} in the ensemble files; C-N {distance} A). BioEmu2 is told "
                f"the chain is continuous, so it will close this in every frame.")
        overlaps = overlap_record(residues, disulfides)
        if overlaps["pairs"]:
            log(f"{tag}WARNING: the starting structure holds {overlaps['pairs']} pair(s) of heavy "
                f"atoms of different residues closer than {STERIC_OVERLAP_A} A (closest "
                f"{overlaps['closest_A']} A, {overlaps['closest']}). It is strained there, and "
                f"every frame starts from it.")
        else:
            log(f"{tag}starting structure: no heavy atoms of different residues closer than "
                f"{STERIC_OVERLAP_A} A")
    else:
        log(f"{tag}start: the sequence alone; the input coordinates are not used")
    return residues, sequence, disulfides, a3m, msa_info


# ---------------------------------------------------------------------------
def cmd_check(args):
    """CPU only: the input can be turned into a BioEmu2 system, and BioEmu2
    would generate exactly the residues that were read."""
    residues, sequence, disulfides, _, _ = describe_input(args)
    import_bioemu2()
    system = build_system(sequence, disulfides)
    built = [r.name for r in system.topology.residues]
    problem = first_mismatch(built, [r["name"] for r in residues])
    if problem:
        sys.exit(f"ERROR: {problem}")
    if args.start == "structure":
        starting_frame(system, residues)       # raises, naming the atoms, if any is missing
        log(f"OK: the structure holds all {system.topology.n_atoms} atoms BioEmu2 starts from.")
    log(f"OK: BioEmu2 would generate {len(built)} residues matching the input, "
        f"{system.topology.n_atoms} atoms, {len(system.bonds)} declared bond(s).")
    return 0


def cmd_selftest(args):
    """GPU: can this image, on this machine, run the real model at all?

    One frame of a 10-residue peptide with a handful of denoising steps,
    sampled from its sequence and then propagated from that frame, so both of
    the model's paths are exercised. The coordinates are meaningless; what
    matters is that the checkpoint loads, the trunk's GPU kernels compile and
    run, and the denoiser returns finite numbers. It costs seconds (7 on an RTX 4090) and is run before Stage 1,
    because the alternative is to find out after an hour of mutagenesis."""
    started = time.time()
    import_bioemu2()
    torch = require_gpu()
    from bioemu2 import MSA, EmuSession
    from bioemu2.sampling import sampler_from_preset

    system = build_system(SELFTEST_SEQUENCE, [])
    model = load_model(args.checkpoint, args.device, args.precision, args.matmul_precision)
    session = EmuSession(system, model=model, mode="equilibrium",
                         msa=MSA({OUT_CHAIN: single_sequence_a3m(SELFTEST_SEQUENCE)}))
    sampler = sampler_from_preset("edm", mode="equilibrium", num_steps=args.steps)
    trajectory = session.sample(num_samples=1, batch_size=1, sampler=sampler, seed=0,
                                progress=False)
    import numpy as np
    if trajectory.n_frames != 1 or trajectory.topology.n_residues != len(SELFTEST_SEQUENCE):
        sys.exit("ERROR: the self-test returned an unexpected trajectory.")
    if not np.isfinite(trajectory.xyz).all():
        sys.exit("ERROR: the self-test produced non-finite coordinates.")
    endpoint = session.propagate(trajectory, lag_time_ns=1.0, sampler=sampler, seed=0,
                                 progress=False)
    if endpoint.n_frames != 1 or not np.isfinite(endpoint.xyz).all():
        sys.exit("ERROR: the self-test's propagation step returned unusable coordinates.")
    log(f"BIOEMU2_SELFTEST=ok  ({torch.cuda.get_device_name(0)}, torch {torch.__version__} "
        f"CUDA {torch.version.cuda}, {time.time() - started:.0f} s)")
    return 0


def cmd_sample(args):
    started = time.time()
    label = args.label
    tag = f"[{label}] " if label else ""
    residues, sequence, disulfides, a3m, msa_info = describe_input(args, label)

    import_bioemu2()
    torch = require_gpu()
    import numpy as np
    from bioemu2 import MSA, EmuSession, save_frames
    from bioemu2.sampling import sampler_from_preset

    system = build_system(sequence, disulfides)
    # Before the model is loaded: an incomplete starting structure should cost
    # a second to report, not the time it takes to read two gigabytes.
    x0 = starting_frame(system, residues) if args.start == "structure" else None
    raw_dir = Path(f"{args.out}_bioemu2")
    raw_dir.mkdir(parents=True, exist_ok=True)
    (raw_dir / "alignment.a3m").write_text(a3m)
    system.to_yaml(raw_dir / "system.yaml")

    model = load_model(args.checkpoint, args.device, args.precision, args.matmul_precision)
    session = EmuSession(system, model=model, mode="equilibrium", msa=MSA({OUT_CHAIN: a3m}))
    batch = min(args.batch, args.frames)
    num_steps = sampler_from_preset("edm", mode="equilibrium").num_steps
    if x0 is not None:
        log(f"{tag}generating {args.frames} frames from the input structure at a "
            f"{args.lag_ns:g} ns lag, batch {batch}, seed {args.seed}, {num_steps} denoising "
            f"steps, on {torch.cuda.get_device_name(0)}")
        # Every frame starts from the same structure and is drawn independently:
        # a bag of samples at one lag, not a trajectory.
        trajectory = session.propagate(x0[[0] * args.frames], lag_time_ns=args.lag_ns,
                                       batch_size=batch, seed=args.seed)
    else:
        log(f"{tag}sampling {args.frames} frames from the sequence, batch {batch}, seed "
            f"{args.seed}, {num_steps} denoising steps, on {torch.cuda.get_device_name(0)}")
        trajectory = session.sample(num_samples=args.frames, batch_size=batch, seed=args.seed)

    report = physicality_report(trajectory, system, args.physicality)
    save_frames(trajectory, raw_dir, physicality=report)

    passed = np.asarray(report.passed, dtype=bool)
    keep = passed if report.checked else np.ones(trajectory.n_frames, dtype=bool)
    n_kept = int(keep.sum())
    reasons = Counter(r for r in report.reasons if r)
    record = {
        "engine": ENGINE,
        "image": read_version_file(),
        "label": label,
        "input_pdb": Path(args.pdb).name,
        "chain_selected": args.chain,
        "chain_written": OUT_CHAIN,
        "numbering": "0-based position in the chain (the convention aSAM writes)",
        "n_residues": len(residues),
        "sequence": sequence,
        "disulfides": [{"positions_1based": [i + 1, j + 1],
                        "input_residue_numbers": [residues[i]["resseq"], residues[j]["resseq"]]}
                       for i, j in disulfides],
        "alignment": msa_info,
        "seed": args.seed,
        "batch_size": batch,
        "num_steps": num_steps,
        "sampler": "edm",
        "start": args.start,
        "mode": "propagation" if args.start == "structure" else "equilibrium",
        "lag_ns": args.lag_ns if args.start == "structure" else None,
        "chain_breaks_in_input": [{"after_residue_in_input": residue_label(residues[i]),
                                   "after_position": i, "c_n_distance_A": d}
                                  for i, d in chain_breaks(residues)],
        "steric_overlaps_in_start": (overlap_record(residues, disulfides)
                                     if args.start == "structure" else None),
        "precision": args.precision,
        "matmul_precision": args.matmul_precision,
        "physicality_mode": args.physicality,
        "physicality_checked": bool(report.checked),
        "frames_generated": int(trajectory.n_frames),
        "frames_kept": n_kept,
        "rejection_reasons": dict(reasons),
        # DCD frame k is frame kept_frames[k] of samples.xtc.
        "kept_frames": [int(i) for i in np.flatnonzero(keep)],
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "gpu": torch.cuda.get_device_name(0),
    }

    def write_record():
        record["seconds"] = round(time.time() - started, 1)
        (raw_dir / "sampling.json").write_text(json.dumps(record, indent=2) + "\n")

    if report.checked:
        log(f"{tag}physicality ({args.physicality}): {n_kept} of {trajectory.n_frames} "
            f"frames passed" + (f"; rejected for: {dict(reasons)}" if reasons else ""))
    else:
        log(f"{tag}physicality: not checked; all {trajectory.n_frames} frames kept")
    if n_kept == 0:
        write_record()
        log(f"ERROR: {tag}no frame passed BioEmu2's physicality check, so there is no")
        log("       ensemble to analyze. The raw frames are in " + str(raw_dir))
        if args.start == "sequence":
            log("       With a single-sequence alignment this usually means the model did")
            log("       not fold this sequence; start from the structure, or supply an")
            log("       alignment with MSA=<file.a3m>.")
        return EXIT_NO_FRAMES
    if n_kept < trajectory.n_frames / 2:
        log(f"WARNING: {tag}fewer than half of the frames passed. Treat this ensemble")
        log("         with caution, and compare the fold controls in Stage 10.")

    record["atoms_written"] = write_asam_convention(trajectory, keep, residues, args.out)

    # Does the ensemble contain the structure it was generated for? Measured on
    # the frames that were kept, since those are what Stage 10 will analyze.
    status = 0
    rmsd = rmsd_to_input(trajectory[keep], residues)
    if rmsd is None:
        record["rmsd_to_input_A"] = None
        log(f"{tag}fold check: not possible (an input residue lacks a CA atom)")
    else:
        closest, median = float(rmsd.min()), float(np.median(rmsd))
        record["rmsd_to_input_A"] = {
            "atoms": "CA, paired by position, after superposition",
            "min": round(closest, 2), "median": round(median, 2),
            "max": round(float(rmsd.max()), 2),
            "threshold": args.fold_check_max,
            "frames_within_threshold": (int((rmsd <= args.fold_check_max).sum())
                                        if args.fold_check_max > 0 else None),
        }
        log(f"{tag}C-alpha RMSD to the input structure: closest frame {closest:.1f} A, "
            f"median {median:.1f} A, farthest {float(rmsd.max()):.1f} A")
        if args.fold_check_max > 0 and closest > args.fold_check_max:
            status = EXIT_FOLD_CHECK
            record["rmsd_to_input_A"]["passed"] = False
            log(f"WARNING: {tag}NO frame is within {args.fold_check_max:g} A of the input "
                f"structure (closest: {closest:.1f} A).")
            if args.start == "structure":
                log("         Every frame started from that structure, so the model moved all")
                log("         of them away from it within the lag. For a wild-type chain that")
                log("         means the model does not hold this fold, and pocket measurements")
                log("         on the ensemble do not describe the protein. For a mutant it can")
                log("         also mean that the mutations displaced the fold: the wild-type")
                log("         ensemble decides which.")
            else:
                log("         From the sequence, nothing but the model ties this ensemble to")
                log("         the structure. For a wild-type chain this means the model did")
                log("         not reproduce the fold, and pocket measurements on the ensemble")
                log("         do not describe the protein; with a single-sequence alignment")
                log("         that is the expected outcome. Start from the structure, or give")
                log("         a real alignment (MSA=<file.a3m>). For a mutant it can also mean")
                log("         that the mutations displaced the fold: the wild-type ensemble")
                log("         decides which.")
        elif args.fold_check_max > 0:
            record["rmsd_to_input_A"]["passed"] = True

    write_record()
    log(f"{tag}wrote {args.out}.top.pdb and {args.out}.traj.dcd "
        f"({n_kept} frames, {record['atoms_written']} atoms, residues 0..{len(residues) - 1})")
    return status


# ---------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(
        description="BioEmu2 ensemble generation for CryptiScan",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = p.add_subparsers(dest="command", required=True)

    def model_options(sp):
        sp.add_argument("--checkpoint",
                        default=os.environ.get("BIOEMU2_CHECKPOINT", DEFAULT_CHECKPOINT),
                        help="local checkpoint; its config.yaml must be beside it")
        sp.add_argument("--device", default="cuda", help="cuda, or cuda:N")
        sp.add_argument("--precision", default="bf16-mixed", choices=("bf16-mixed", "32-true"),
                        help="trunk embedding precision (BioEmu2's default: bf16-mixed)")
        sp.add_argument("--matmul-precision", default="high",
                        choices=("highest", "high", "medium"),
                        help="float32 matmul precision while denoising (BioEmu2's default: high)")

    def input_options(sp):
        sp.add_argument("--pdb", required=True, help="structure holding the chain")
        sp.add_argument("--chain", required=True, help="chain letter in that file")
        sp.add_argument("--msa", default="single",
                        help="'single' (the sequence alone) or a local A3M file")
        sp.add_argument("--max-query-substitutions", type=int, default=0,
                        help="positions at which the A3M's query row may differ from the "
                             "chain (0 for the wild type; the number of mutations for a mutant)")
        sp.add_argument("--start", default="structure", choices=STARTS,
                        help="structure (default): every frame is a sample of where the "
                             "coordinates in --pdb could be after --lag-ns. sequence: the "
                             "sequence and alignment alone; the coordinates are not used")
        sp.add_argument("--lag-ns", type=float, default=DEFAULT_LAG_NS, metavar="NS",
                        help="with --start structure, the time lag in nanoseconds "
                             f"(default {DEFAULT_LAG_NS:g}; BioEmu2 recommends "
                             f"{LAG_RANGE_NS[0]:g}-{LAG_RANGE_NS[1]:g}). Not a simulation "
                             "length: it conditions how far frames spread from the start")

    c = sub.add_parser("check", help="CPU: validate an input chain, no model")
    input_options(c)
    c.set_defaults(func=cmd_check)

    t = sub.add_parser("selftest", help="GPU: one frame of a small peptide")
    model_options(t)
    t.add_argument("--steps", type=int, default=4, help="denoising steps (default 4)")
    t.set_defaults(func=cmd_selftest)

    s = sub.add_parser("sample", help="GPU: generate an ensemble")
    input_options(s)
    model_options(s)
    s.add_argument("--out", required=True,
                   help="output prefix: <out>.top.pdb, <out>.traj.dcd, <out>_bioemu2/")
    s.add_argument("-n", "--frames", type=int, required=True, help="frames to generate")
    s.add_argument("-b", "--batch", type=int, default=32, help="frames denoised together")
    s.add_argument("--seed", type=int, required=True,
                   help="how the seed is spread over batches depends on the batch size, "
                        "so the same seed AND batch size are needed to repeat a run")
    s.add_argument("--physicality", default="high_quality", choices=PHYSICALITY_MODES,
                   help="BioEmu2 check that a frame must pass to be kept; no_filter keeps all")
    s.add_argument("--fold-check-max", type=float, default=0.0, metavar="ANGSTROM",
                   help="exit with status 4, after writing everything, if NO kept frame "
                        "is within this C-alpha RMSD of the input structure. 0 (default) "
                        "only reports the numbers")
    s.add_argument("--label", default="", help="name used in log lines, e.g. 'wild type'")
    s.set_defaults(func=cmd_sample)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if getattr(args, "frames", 1) < 1 or getattr(args, "batch", 1) < 1:
        sys.exit("ERROR: --frames and --batch must be positive.")
    if not getattr(args, "lag_ns", 1.0) > 0:
        sys.exit("ERROR: --lag-ns must be a positive number of nanoseconds.")
    try:
        return args.func(args)
    except InputError as exc:
        sys.exit(f"ERROR: {exc}")


if __name__ == "__main__":
    sys.exit(main())
