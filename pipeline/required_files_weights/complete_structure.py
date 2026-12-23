#!/usr/bin/env python3
"""Rebuild the heavy atoms a structure lacks, the way Stage 6 does for the mutant.

    /opt/conda/envs/mutate/bin/python3 complete_structure.py IN.pdb OUT.pdb [--threads N]

BioEmu2 can start an ensemble from a structure only if that structure holds
every heavy atom, and it does not fill atoms in. Deposited chains usually
lack a few side chains (the 2WGB example lacks two arginines). The mutant
never has this problem: Stage 6 (openmm_mutate.py) rebuilds whatever is
missing while it builds the mutation, and relaxes it. The wild type goes
through no such stage, so it comes here.

What it does:

  * Missing ATOMS of residues that are present are rebuilt, and the side
    chains that had atoms rebuilt are relaxed, by running Stage 6's own
    script in its "relaxing only" mode (a residue "mutated" to what it
    already is). Same force field, same anneal, same rule for what may move:
    the side chains of the rebuilt residues and nothing else. The mutant and
    the wild type are then prepared by one procedure, not two.
  * Missing RESIDUES are not modelled. A chain break stays a chain break, as
    everywhere else in this pipeline.
  * Every atom outside those side chains, the whole backbone included, keeps
    its coordinates exactly. This is checked on the result, not assumed.
  * No hydrogens are written, and chain IDs and residue numbers are kept.

Why the relaxation is not optional. PDBFixer places a missing side chain from
a template and accepts it once nothing is closer than 1.3 A, which is far
inside a steric overlap. Measured on 2WGB chain A: placed without relaxation,
the rebuilt ARG168 sat with its CD 2.14 A from a carbon of LEU96, where the
deposited structure and the Stage 6 mutant have no heavy atoms of different
residues closer than 2.5 A at all. The mutant would then start from a relaxed
structure and the wild type from a strained one, and the two ensembles would
differ for a reason that has nothing to do with the mutations. The closest
contact of the rebuilt side chains is printed for every run.

When only a chain-terminal atom (OXT) is missing there is no side chain to
relax, and it is placed with PDBFixer. --no-relax does that for everything:
it is for a quick mechanical test, not for a structure an ensemble is
started from.

Reproducibility is Stage 6's: one thread is the only setting found to
reproduce (--threads, default 1), at about ten minutes for a chain this size.

Exit status 0 whether or not anything had to be added; 1 if the result fails
its checks, in which case nothing is written.
"""

import argparse
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SEED = 20261218                # PDBFixer placement when nothing is relaxed
BACKBONE = {"N", "CA", "C", "O", "OXT"}     # what Stage 6 holds fixed in a mobile residue
MOVED_TOLERANCE_A = 0.0015     # PDB coordinates carry three decimals
CLASH_A = 2.5                  # nothing unbonded sits closer than this


def log(msg):
    print(f"[COMPLETE] {msg}", flush=True)


# --------------------------------------------------------------------------
# Checks on the result. Standard library only, so they are unit-tested
# without OpenMM (tests/test_complete_structure.py).
# --------------------------------------------------------------------------
def read_heavy_atoms(path):
    """[(residue_key, residue_name, atom_name, (x, y, z))] in file order, for
    heavy atoms. residue_key is (chain, number, insertion code)."""
    out, seen = [], set()
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if element == "H" or (not element and name.lstrip("0123456789").startswith("H")):
                continue
            key = (line[21], int(line[22:26]), line[26].strip())
            if (key, name) in seen:        # a second alternate location
                continue
            seen.add((key, name))
            out.append((key, line[17:20].strip(), name,
                        (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
    return out


def residue_order(atoms):
    order = []
    for key, resname, _, _ in atoms:
        if not order or order[-1][0] != key:
            order.append((key, resname))
    return order


def compare(before, after, relaxed):
    """What changed between the input and the result.

    relaxed is the set of residue keys whose side chains were allowed to move.
    Returns a dict:
      residues_differ  True if the two do not hold the same residues in order
      lost             atoms of the input that the result lacks
      added            atoms of the result that the input lacked
      moved_fixed      largest displacement of an atom that had to stay put
                       (everything but the side chains of relaxed residues)
      moved_fixed_at   that atom
      moved_relaxed    largest displacement of an atom that was there before
                       and was allowed to move
    """
    result = {"residues_differ": residue_order(before) != residue_order(after)}
    old = {(key, name): xyz for key, _, name, xyz in before}
    new = {(key, name): xyz for key, _, name, xyz in after}
    result["lost"] = sorted(set(old) - set(new))
    result["added"] = sorted(set(new) - set(old))
    result["moved_fixed"], result["moved_fixed_at"], result["moved_relaxed"] = 0.0, None, 0.0
    for atom, xyz in old.items():
        if atom not in new:
            continue
        distance = math.dist(xyz, new[atom])
        key, name = atom
        if key in relaxed and name not in BACKBONE:
            result["moved_relaxed"] = max(result["moved_relaxed"], distance)
        elif distance > result["moved_fixed"]:
            result["moved_fixed"], result["moved_fixed_at"] = distance, atom
    return result


def closest_contact(atoms, residues):
    """(distance, atom, other_atom): the closest approach of a side-chain atom
    of one of `residues` to an atom of a residue at least two away along the
    chain (or in another chain). None if there is nothing to measure.

    Neighbours in sequence are left out because atoms two bonds apart across
    the peptide bond are closer than any unbonded pair."""
    position = {key: i for i, (key, _) in enumerate(residue_order(atoms))}
    mine = [a for a in atoms if a[0] in residues and a[2] not in BACKBONE]
    best = None
    for key, resname, name, xyz in mine:
        for other in atoms:
            if other[0][0] == key[0] and abs(position[other[0]] - position[key]) < 2:
                continue
            distance = math.dist(xyz, other[3])
            if best is None or distance < best[0]:
                best = (distance, (key, resname, name), (other[0], other[1], other[2]))
    return best


def label(atom):
    (chain, number, icode), resname, name = atom
    return f"{resname}{number}{icode} {name}"


def pick_target(rebuilt):
    """The residue Stage 6's script is pointed at: the first rebuilt residue
    it can address. Its command line takes a residue number without an
    insertion code, so a residue that has one cannot be the target."""
    for key, resname in rebuilt:
        if not key[2]:
            return key, resname
    return None


# --------------------------------------------------------------------------
# The two ways of building
# --------------------------------------------------------------------------
def place_only(src, dst, seed, threads):
    """PDBFixer places what is missing. Nothing is relaxed."""
    import numpy as np
    import openmm
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer

    random.seed(seed)
    np.random.seed(seed)
    platform = openmm.Platform.getPlatformByName("CPU")
    platform.setPropertyDefaultValue("Threads", str(threads))
    fixer = PDBFixer(filename=str(src), platform=platform)
    fixer.findMissingResidues()
    fixer.missingResidues = {}             # a chain break stays a chain break
    fixer.findMissingAtoms()
    if fixer.missingAtoms or fixer.missingTerminals:
        fixer.addMissingAtoms(seed=seed)
    with open(dst, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)


def what_is_missing(src):
    """([(residue_key, residue_name, [atom names])], n_terminal_atoms) as
    PDBFixer sees it."""
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(src))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    key = lambda r: (r.chain.id, int(r.id), r.insertionCode.strip())
    rebuilt = [(key(r), r.name, [a.name for a in atoms]) for r, atoms in fixer.missingAtoms.items()]
    terminal = [(key(r), r.name, list(names)) for r, names in fixer.missingTerminals.items()]
    return rebuilt, terminal


def relax_with_stage6(src, dst, target, threads, script):
    """Run Stage 6's script on a copy of src, 'mutating' the target residue to
    what it already is. It rebuilds every missing heavy atom and relaxes the
    side chains of the residues it rebuilt (the target is one of them)."""
    (chain, number, _), resname = target
    with tempfile.TemporaryDirectory(prefix="complete_structure_") as tmp:
        shutil.copyfile(src, Path(tmp) / "wildtype.pdb")
        command = [sys.executable, str(script), "wildtype", str(number), resname, chain.strip(),
                   "--threads", str(threads)]
        done = subprocess.run(command, cwd=tmp)
        built = Path(tmp) / f"wildtype{resname}{number}.pdb"
        if done.returncode != 0 or not built.is_file():
            log(f"ERROR: {Path(script).name} exited with status {done.returncode} "
                f"and {'wrote no' if not built.is_file() else 'a'} structure")
            return False
        shutil.copyfile(built, dst)
    return True


def main():
    p = argparse.ArgumentParser(description="Rebuild missing heavy atoms as Stage 6 does")
    p.add_argument("input", help="structure to complete")
    p.add_argument("output", help="where to write it")
    p.add_argument("--threads", type=int, default=1,
                   help="CPU platform thread count (default 1, the only value Stage 6 "
                        "found to reproduce)")
    p.add_argument("--seed", type=int, default=SEED,
                   help="seed for PDBFixer when atoms are only placed; the relaxation "
                        "uses Stage 6's own seed")
    p.add_argument("--no-relax", action="store_true",
                   help="place the missing atoms and do not relax them. For a quick "
                        "mechanical test; the result can hold steric overlaps")
    p.add_argument("--mutate-script", default=str(Path(__file__).resolve().parent / "openmm_mutate.py"),
                   help="Stage 6's script (default: openmm_mutate.py beside this file)")
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be >= 1")

    rebuilt, terminal = what_is_missing(a.input)
    for key, resname, names in rebuilt:
        log(f"adding to {resname}{key[1]}{key[2]}: {' '.join(names)}")
    for key, resname, names in terminal:
        log(f"adding terminal atom(s) to {resname}{key[1]}{key[2]}: {' '.join(names)}")
    relaxed = {key for key, _, _ in rebuilt}
    target = pick_target([(key, resname) for key, resname, _ in rebuilt])

    scratch = Path(a.output).with_name(Path(a.output).name + ".part")
    if not rebuilt and not terminal:
        log("nothing is missing; the structure is written unchanged")
        place_only(a.input, scratch, a.seed, a.threads)
        relaxed = set()
    elif not rebuilt or a.no_relax or target is None:
        if rebuilt and a.no_relax:
            log("--no-relax: the rebuilt side chains are placed and NOT relaxed")
        elif rebuilt:
            log("WARNING: every residue with rebuilt atoms has an insertion code, which Stage 6's "
                "script cannot address; the side chains are placed and NOT relaxed")
        place_only(a.input, scratch, a.seed, a.threads)
        relaxed = set()
    else:
        names = ", ".join(f"{resname}{key[1]}{key[2]}" for key, resname, _ in rebuilt)
        log(f"relaxing the rebuilt side chain(s) with Stage 6's procedure "
            f"({Path(a.mutate_script).name}, {a.threads} thread(s)): {names}")
        if not relax_with_stage6(a.input, scratch, target, a.threads, a.mutate_script):
            scratch.unlink(missing_ok=True)
            sys.exit(1)

    # The promises above, checked on the file that was built.
    before, after = read_heavy_atoms(a.input), read_heavy_atoms(scratch)
    change = compare(before, after, relaxed)
    still_missing, still_terminal = what_is_missing(scratch)
    problems = []
    if change["residues_differ"]:
        problems.append("the result does not hold the same residues in the same order")
    if change["lost"]:
        problems.append(f"{len(change['lost'])} atom(s) of the input are gone")
    if change["moved_fixed"] > MOVED_TOLERANCE_A:
        key, name = change["moved_fixed_at"]
        problems.append(f"an atom that had to stay put moved {change['moved_fixed']:.3f} A "
                        f"({key[1]}{key[2]} {name})")
    if still_missing or still_terminal:
        problems.append("heavy atoms are still missing from the result")
    if problems:
        for problem in problems:
            log(f"ERROR: {problem}; refusing to write.")
        scratch.unlink(missing_ok=True)
        sys.exit(1)

    rebuilt_keys = {key for key, _, _ in rebuilt}
    contact = closest_contact(after, rebuilt_keys)
    if contact:
        distance, mine, other = contact
        log(f"closest contact of a rebuilt side chain: {distance:.2f} A ({label(mine)} - {label(other)})")
        if distance < CLASH_A:
            log(f"WARNING: that is closer than {CLASH_A} A, a steric overlap. The ensemble "
                f"would start from a strained structure.")
    os.replace(scratch, a.output)
    summary = f"{len(change['added'])} atom(s) added"
    if relaxed:
        summary += (f"; {len(relaxed)} side chain(s) relaxed (their atoms that were present "
                    f"moved up to {change['moved_relaxed']:.2f} A)")
    log(f"{summary}; every other atom unmoved -> {a.output}")


if __name__ == "__main__":
    main()
