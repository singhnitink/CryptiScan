#!/bin/bash
# ==============================================================================
# Fetch an alignment for one protein chain from the public ColabFold server
# ==============================================================================
#
#     bash fetch_colabfold_alignment.sh STRUCTURE.pdb CHAIN OUTPUT.a3m
#
# THIS SENDS THE SEQUENCE OF THAT CHAIN TO https://api.colabfold.com, a public
# server run by the ColabFold project. Nothing else is sent: not the
# coordinates, not the file name, not who you are. If the sequence must not
# leave this machine, do not run this script; make the alignment against a
# local sequence database instead.
#
# It exists because launch_pipeline_local_bioemu.sh never contacts a server,
# by design, while BioEmu2 does not reproduce a fold from the sequence alone
# (measured on 2WGB: no frame within 15 A of the crystal structure without an
# alignment). Getting the alignment is therefore a separate, deliberate step:
#
#     bash fetch_colabfold_alignment.sh 2wgb.pdb A 2wgb_A.a3m
#     PDB=2WGB MSA=2wgb_A.a3m bash launch_pipeline_local_bioemu.sh
#
# STRUCTURE must hold the chain as the pipeline reads it: the <pdb>.pdb that
# Stage 2 writes (it is in the archive of every run), or any file in which
# that chain has the same residues in the same order. The sequence is read
# from it by the very code the launcher's ensemble stage uses, and the
# alignment that comes back is put through that stage's own acceptance test
# before it is written, so a file this script writes is one the launcher will
# take. Where the deposited chain has a break, the missing residues are absent
# from the query as well, exactly as they are absent from what BioEmu2 is
# given.
#
# The search is BioEmu2's own: the request BioEmu2 would make by default
# (ColabFold MMseqs2, UniRef plus environmental databases), run inside the
# BioEmu2 image. ColabFold asks that its public server be queried serially
# and not in bulk; this fetches one alignment per call.
#
# Needs: the BioEmu2 image (CONTAINER, default pipeline_local_bioemu.sif beside
# this script) and network access. No GPU.
# ==============================================================================

set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
die() { echo "ERROR: $1" >&2; shift; for _l in "$@"; do echo "       $_l" >&2; done; exit 1; }

[ $# -eq 3 ] || die "usage: bash fetch_colabfold_alignment.sh STRUCTURE.pdb CHAIN OUTPUT.a3m" \
    "This sends the chain's sequence to https://api.colabfold.com."
STRUCTURE="$1"; CHAIN="$2"; OUTPUT="$3"
CONTAINER="${CONTAINER:-${SCRIPT_DIR}/pipeline_local_bioemu.sif}"

[ -f "$STRUCTURE" ] || die "structure file not found: $STRUCTURE"
[ ${#CHAIN} -eq 1 ] || die "CHAIN must be one chain letter (got '$CHAIN')"
[ ! -e "$OUTPUT" ] || die "$OUTPUT already exists." \
    "An alignment is not fetched twice by accident: remove the file to fetch a new one."
OUT_DIR="$(cd "$(dirname "$OUTPUT")" 2>/dev/null && pwd)" \
    || die "the directory for $OUTPUT does not exist"
OUTPUT="$OUT_DIR/$(basename "$OUTPUT")"

if command -v apptainer &>/dev/null; then RUNTIME=apptainer
elif command -v singularity &>/dev/null; then RUNTIME=singularity
else die "neither Apptainer nor Singularity is installed."; fi
[ -f "$CONTAINER" ] || die "container image not found: $CONTAINER"
$RUNTIME exec "$CONTAINER" test -r /opt/pipeline/bioemu2_ensemble.py 2>/dev/null \
    || die "$CONTAINER holds no BioEmu2." "This needs the image built from pipeline_local_bioemu.def."

# Staged beside the output, which is the one place known to be writable, and
# bound into the container explicitly: the structure may live anywhere.
WORK="$(mktemp -d "$OUT_DIR/.fetch_alignment.XXXXXX")" || die "cannot write to $OUT_DIR"
trap '[ -n "$WORK" ] && rm -rf "$WORK"' EXIT
cp "$STRUCTURE" "$WORK/in.pdb" || die "could not read $STRUCTURE"

# The chain is read, and the reply checked, with the functions of the
# ensemble driver that is baked into the image.
read -r -d '' FETCH <<'PYTHON'
import importlib.util, sys

pdb, chain, out = sys.argv[1:4]
spec = importlib.util.spec_from_file_location("driver", "/opt/pipeline/bioemu2_ensemble.py")
driver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(driver)
try:
    sequence = driver.sequence_of(driver.read_chain(pdb, chain))
except driver.InputError as exc:
    sys.exit("ERROR: %s" % exc)

print("Chain %s: %d residues." % (chain, len(sequence)))
print("Sending this sequence, and nothing else, to https://api.colabfold.com :")
for i in range(0, len(sequence), 60):
    print("    " + sequence[i:i + 60])
sys.stdout.flush()

driver.import_bioemu2()
from bioemu2 import Protein, System, get_msa

alignment = get_msa(System([Protein(sequence=sequence, asym_ids=["A"])]))
# The launcher's own test of an alignment file: the first row is this chain,
# ungapped, and every other row spans the same columns.
try:
    text, _, depth = driver.retarget_a3m(alignment.a3m(), sequence, 0)
except driver.InputError as exc:
    sys.exit("ERROR: the alignment ColabFold returned is not usable: %s" % exc)
with open(out, "w") as fh:
    fh.write(text)
print("ALIGNMENT_DEPTH=%d" % depth)
PYTHON

# BioEmu2 creates a cache directory when it is imported, and keeps the raw
# reply in another; both go to the staging directory and are removed with it.
$RUNTIME exec --bind "$WORK" \
    --env "XDG_CACHE_HOME=$WORK/cache" --env "NUMBA_CACHE_DIR=$WORK/cache/numba" \
    --env "BIOEMU2_MSA_CACHE=$WORK/colabfold" \
    "$CONTAINER" /opt/conda/envs/bioemu/bin/python3 -c "$FETCH" \
        "$WORK/in.pdb" "$CHAIN" "$WORK/out.a3m" 2> "$WORK/stderr.log" | tee "$WORK/stdout.log"
if [ "${PIPESTATUS[0]}" -ne 0 ] || [ ! -s "$WORK/out.a3m" ]; then
    grep -vE 'libcue_ops|pynvml|nvidia-smi|GPU information|^INFO:' "$WORK/stderr.log" | tail -n 12 >&2
    die "no alignment was fetched." \
        "If the lines above show a network error, this machine cannot reach" \
        "api.colabfold.com; the alignment then has to be made another way."
fi

mv "$WORK/out.a3m" "$OUTPUT" || die "could not write $OUTPUT"
echo "Wrote $OUTPUT"
echo "    depth  : $(sed -n 's/^ALIGNMENT_DEPTH=//p' "$WORK/stdout.log") sequences, the chain itself first"
echo "    size   : $(wc -c < "$OUTPUT") bytes"
echo "    sha256 : $(sha256sum "$OUTPUT" | cut -d' ' -f1)"
echo "Use it with:  MSA=$OUTPUT bash launch_pipeline_local_bioemu.sh"
