#!/usr/bin/env python3
"""Turn BioEmu2's uv.lock into a pip constraints file.

BioEmu2's pyproject.toml gives ranges ("torch>=2.11,<2.14", "numpy<2.5", bare
"mdtraj"). Installed against those, the image would contain whatever PyPI
offered on the day it was built. Upstream records the exact versions it tests
with in uv.lock, at the same commit, so those are the versions to install.

uv.lock is written for the `uv` tool and points at a package index that is
not reachable from outside the organization that wrote it. The versions in
it are ordinary PyPI releases, though, so this script reduces the lock to
"name==version" lines and pip resolves them from PyPI:

    python3 bioemu2_lock_to_constraints.py /opt/bioemu2/uv.lock cuda \
        > /opt/bioemu2-constraints.txt
    pip install -c /opt/bioemu2-constraints.txt "/opt/bioemu2[cuda]"

A constraint applies only to a package pip decides to install, so entries for
packages this install never pulls in (development tools, the other CUDA
build) are harmless.

torch is the one package locked at two versions: a plain release for the
`cuda` extra and a "+cu126" local build for `cuda12`. The second argument
says which extra the image is being built for.
"""

import sys
import tomllib

EXTRAS = ("cuda", "cuda12")


def constraints(lock, extra):
    """Sorted 'name==version' lines for one extra."""
    if extra not in EXTRAS:
        raise ValueError(f"extra must be one of {EXTRAS}, got '{extra}'")
    # A "+local" version is a build from a specific wheel index; only the
    # cuda12 extra uses one.
    want_local = extra == "cuda12"
    chosen = {}
    for package in lock.get("package", []):
        name, version = package.get("name"), package.get("version")
        if not name or not version or name == "bioemu2":
            continue
        # First entry wins, unless a later one is the variant this extra wants.
        if name not in chosen or ("+" in version) == want_local:
            chosen[name] = version
    return [f"{name}=={version}" for name, version in sorted(chosen.items())]


def main(argv):
    if len(argv) != 3:
        sys.exit(f"usage: {argv[0]} <uv.lock> <{'|'.join(EXTRAS)}>")
    with open(argv[1], "rb") as fh:
        lock = tomllib.load(fh)
    try:
        lines = constraints(lock, argv[2])
    except ValueError as exc:
        sys.exit(f"ERROR: {exc}")
    if not lines:
        sys.exit(f"ERROR: {argv[1]} lists no packages")
    print(f"# Generated from BioEmu2's uv.lock for the '{argv[2]}' extra. Do not edit.")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv)
