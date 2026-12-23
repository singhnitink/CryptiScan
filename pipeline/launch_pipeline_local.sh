#!/bin/bash

# ==============================================================================
# CryptiScan Pipeline Launcher (Local / Offline Version)
# ==============================================================================
# Edit Section 1, or set the same names in the environment -- every setting in
# Sections 1 and 2 honors an environment variable of the same name, so
#
#     PDB=1LZT CHAIN=P DEVICE=cpu FRAMES=100 bash launch_pipeline_local.sh
#
# works without touching this file. Everything has a working default.
#
#     DRYRUN=1 bash launch_pipeline_local.sh
#
# prints what a run would use and exits without creating or running anything.
#
# Workflow (twelve stages, all automatic):
#    1. Fetch the entry from RCSB (or take a local file) and split protein /
#       ligands (waters dropped)
#    2. Select chain $CHAIN; every later stage uses this chain
#    3. Check for standard residues and report chain breaks. A break in the
#       deposited model is REPORTED, not repaired: it is logged and written to
#       the manifest, and the missing residues are not modeled.
#    4. Score per-residue crypticity locally with ProtT5 (no network call)
#    5. Score substitutions with ESM-1v, restricted to charged/polar residues
#    6. Build the relaxed mutant with PDBFixer + OpenMM, then validate it for aSAM
#    7. Generate the MUTANT ensemble with aSAM
#    8. Generate the matched WILD-TYPE ensemble with aSAM
#    9. Cluster the mutant ensemble (PCA + k-means)
#   10. Quantify the cryptic pocket in BOTH ensembles (fpocket, guided)
#   11. Draw the figures and write the statistics table
#   12. Build the run report and archive everything
#
# NOTHING asks you for residue numbers. The cryptic residues come from the
# crypticity ranking, and Stage 10 maps them into aSAM's renumbered topology by
# walking the chain in file order, so no offset is ever assumed.
#
# Host requirements: Linux and Apptainer. No host Python, CUDA toolkit or
# scientific packages. Everything else is in the .sif.
#
# A GPU (NVIDIA driver >= 525) is strongly recommended but NOT required: with
# DEVICE=auto the launcher tests whether the GPU can actually execute a kernel
# and falls back to CPU if it cannot, and DEVICE=cpu forces that path. Every
# stage runs on CPU; Stages 7-8 are the slow ones, so lower FRAMES to match.
#
# Stage 1 reaches files.rcsb.org, so point PDB at a local .pdb path if this
# machine has no internet access.
#
# Exit status: 0 = every stage ran and the archive verified; 1 = stopped on an
# error before the ensembles; 2 = finished, but a stage failed or the archive
# could not be verified (whatever was produced is kept, and the stages that
# failed are listed at the end).
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INVOCATION_DIR="$PWD"

# Every setting below can come from the environment, and several have short,
# generic names (MODE, TOP, SEED, DEVICE). A variable of the same name left
# exported in the calling shell for some unrelated reason would silently
# reconfigure the run. Record, BEFORE any default is applied, which settings
# arrived from outside, so the banner and the dry run can say so.
SETTING_NAMES="PDB CHAIN DEVICE SEED JOBNAME CONTAINER TOP MODE STRATEGY
MUTATION_SET MUTATE_THREADS FRAMES TEMPERATURE BATCH RUN_WT_ENSEMBLE
RUN_CLUSTERING N_CLUSTERS PCA_DIM POCKET_ANALYSIS POCKET_MIN_EXPLICIT
POCKET_MIN_OVERLAP POCKET_MAX_DIST POCKET_SPECIFICITY POCKET_KEEP_FRAMES
POCKET_NPROC POCKET_SCRATCH MAKE_FIGURES"
FROM_ENVIRONMENT=""
for _name in $SETTING_NAMES; do
    [ -n "${!_name+set}" ] && FROM_ENVIRONMENT="${FROM_ENVIRONMENT:+$FROM_ENVIRONMENT }$_name"
done

cd "$SCRIPT_DIR"

# ------------------------------------------------------------------------------
# Helpers for checking settings. Every check runs before anything is created,
# so a mistyped value costs a second, not the hours it takes to reach the stage
# that would have tripped over it.
# ------------------------------------------------------------------------------
die() { echo "ERROR: $1" >&2; shift; for _l in "$@"; do echo "       $_l" >&2; done; exit 1; }

# The C locale makes [0-9] mean exactly the ten ASCII digits. In a UTF-8
# locale it is a collation range and also matches full-width digits.
is_uint()   { local LC_ALL=C; case "$1" in ''|*[!0-9]*) return 1 ;; esac; return 0; }
is_number() { local LC_ALL=C; case "$1" in ''|.|*[!0-9.]*|*.*.*) return 1 ;; esac; return 0; }

need_positive_int() {      # NAME
    local v="${!1}"
    is_uint "$v" && [ "${#v}" -le 9 ] && [ "$((10#$v))" -gt 0 ] \
        || die "$1 must be a positive whole number (got '$v')"
    # Drop leading zeros: bash arithmetic would read 0100 as octal.
    printf -v "$1" '%d' "$((10#$v))"
}
need_number() {            # NAME
    is_number "${!1}" || die "$1 must be a number (got '${!1}')"
}

# Accept the spellings people actually type. A bare '= true' string test
# silently selects the opposite behavior for 1/yes/on -- and for
# POCKET_SPECIFICITY it would actively add --no-specificity.
is_true() {                # VALUE [NAME]
    case "${1,,}" in
        true|1|yes|y|on)  return 0 ;;
        false|0|no|n|off) return 1 ;;
        *) die "${2:-a boolean setting} must be true or false (got '$1')" ;;
    esac
}

# A relative path means "relative to where I ran the command", not relative to
# this script. This launcher changes into its own directory, so every path
# setting is made absolute first. A file found beside the script is accepted
# as well, which is what a relative path written into Section 1 would mean.
absolute_if_file() {       # VALUE
    case "$1" in
        /*) printf '%s' "$1" ;;
        *)  if   [ -f "$INVOCATION_DIR/$1" ]; then printf '%s' "$INVOCATION_DIR/$1"
            elif [ -f "$SCRIPT_DIR/$1" ];     then printf '%s' "$SCRIPT_DIR/$1"
            else printf '%s' "$1"; fi ;;
    esac
}

# ==============================================================================
# 1. USER CONFIGURATION  --  this is the only block you need to edit
# ==============================================================================
PDB="${PDB:-2WGB}"             # PDB accession code, or a path to a local .pdb
CHAIN="${CHAIN:-auto}"         # chain to analyze. "auto" takes the first chain
                               # present in the file and says which one it took.
                               # There is no guarantee that an entry HAS a chain
                               # A, so name the one you want (CHAIN=P) whenever
                               # the structure holds more than one.

# ==============================================================================
# 2. ADVANCED SETTINGS  --  defaults are the ones used in the paper
# ==============================================================================

# --- hardware ---
DEVICE="${DEVICE:-auto}"       # auto | cuda | cpu.
                               #   auto : use the GPU only if it can actually
                               #          execute, and fall back to CPU if it
                               #          cannot. Testing torch.cuda.is_available()
                               #          is NOT enough: it returns true for a
                               #          card whose architecture the pinned
                               #          torch build has no kernels for, and
                               #          the run then dies mid-stage.
                               #   cpu  : forced. Every stage works, but the two
                               #          ensembles cost minutes per frame, so
                               #          drop FRAMES to something small.

# --- design ---
TOP="${TOP:-5}"                # cryptic residues to MUTATE. Residues whose wild
                               # type is already charged/polar are scored but
                               # skipped, and the scan walks further down the
                               # ranking, so this many are always delivered.
MODE="${MODE:-combined}"       # combined = all mutations in one structure
                               # independent = one structure per mutation
STRATEGY="${STRATEGY:-esm}"    # esm = ESM-1v chooses the substitution
MUTATION_SET="${MUTATION_SET:-charged_polar}"
                               # charged_polar | charged | polar | all | "ASP,GLU,..."
                               # Burying a charge or polar group is what
                               # destabilizes the closed state. "all" reverts to
                               # the unrestricted scan, which picks conservative
                               # nonpolar swaps and leaves the pocket shut.

# --- mutagenesis (Stage 6) ---
MUTATE_THREADS="${MUTATE_THREADS:-1}"
                               # CPU threads for the OpenMM side-chain build.
                               # ONE is the only value that reproduces:
                               # measured, two runs on identical input with 8
                               # threads end several angstroms apart. One
                               # thread is also slow -- roughly ten minutes
                               # per mutation, so most of an hour for five.
                               # Raise it only if you do not need the mutant
                               # structure to be exactly reproducible.

# --- ensembles (Stages 7 and 8). BOTH ensembles use these values; a difference
#     in frames, temperature or seed between them invalidates the comparison. ---
FRAMES="${FRAMES:-2000}"       # conformations per ensemble
TEMPERATURE="${TEMPERATURE:-300}"   # kelvin, passed to aSAM as -T
BATCH="${BATCH:-4}"
SEED="${SEED:-20261218}"       # RNG seed for the ensembles. aSAM exposes no
                               # seed argument of its own, so the launcher
                               # seeds torch/numpy/random in the interpreter
                               # before calling it. BOTH ensembles get the same
                               # value: that is what makes the mutant and
                               # wild-type runs comparable, and what makes a
                               # published number reproducible. The value used
                               # is written to run_settings.txt in the archive.
RUN_WT_ENSEMBLE="${RUN_WT_ENSEMBLE:-true}"
                               # the wild-type reference. NOT optional for a
                               # meaningful result: a pocket volume with no
                               # reference cannot be interpreted. Costs a
                               # second aSAM run.

# --- clustering (Stage 9) ---
RUN_CLUSTERING="${RUN_CLUSTERING:-true}"
N_CLUSTERS="${N_CLUSTERS:-10}"
PCA_DIM="${PCA_DIM:-10}"

# --- pocket quantification (Stage 10) ---
POCKET_ANALYSIS="${POCKET_ANALYSIS:-true}"
POCKET_MIN_EXPLICIT="${POCKET_MIN_EXPLICIT:-2}"
                               # fpocket -u: how many of an alpha sphere's four
                               # contact atoms must belong to the cryptic
                               # residues. fpocket's own default is 4, i.e. all
                               # four, which returns NO pocket at all for a site
                               # of five residues. This value changes the
                               # absolute volume, so keep one setting across
                               # every run you intend to compare and report it.
POCKET_MIN_OVERLAP="${POCKET_MIN_OVERLAP:-2}"    # min cryptic residues lining the pocket
POCKET_MAX_DIST="${POCKET_MAX_DIST:-12.0}"       # max A, pocket centroid to cryptic-site centroid
POCKET_SPECIFICITY="${POCKET_SPECIFICITY:-true}"
                               # also run unguided detection, giving the summed
                               # volume of every OTHER pocket. This is what
                               # separates a site-specific opening from a
                               # general loosening of the surface. Doubles the
                               # Stage 10 runtime.
POCKET_KEEP_FRAMES="${POCKET_KEEP_FRAMES:-false}"
                               # true = keep every frame as a PDB together with
                               # fpocket's output for it, under
                               # pocket_analysis/frames/, so single frames can
                               # be opened and looked at. Several gigabytes
                               # for two 2000-frame ensembles, all of which
                               # then goes into the archive.
POCKET_NPROC="${POCKET_NPROC:-$(nproc)}"
POCKET_SCRATCH="${POCKET_SCRATCH:-${TMPDIR:-/tmp}}"
                               # LOCAL disk. Per-frame temporaries on network
                               # storage dominate the runtime.

# --- figures (Stage 11) ---
MAKE_FIGURES="${MAKE_FIGURES:-true}"

# ==============================================================================
# 3. Check the settings, then derive the job directory and container
# ==============================================================================
case "$DEVICE" in
    auto|cuda|cpu) ;;
    *) die "DEVICE must be auto, cuda or cpu (got '$DEVICE')" ;;
esac
case "$MODE" in
    combined|independent) ;;
    *) die "MODE must be combined or independent (got '$MODE')" ;;
esac
case "$STRATEGY" in
    esm|manual) ;;
    *) die "STRATEGY must be esm or manual (got '$STRATEGY')" ;;
esac
for _n in TOP MUTATE_THREADS FRAMES BATCH N_CLUSTERS PCA_DIM \
          POCKET_MIN_EXPLICIT POCKET_MIN_OVERLAP POCKET_NPROC; do
    need_positive_int "$_n"
done
need_number TEMPERATURE
need_number POCKET_MAX_DIST
for _b in RUN_WT_ENSEMBLE RUN_CLUSTERING POCKET_ANALYSIS POCKET_SPECIFICITY \
          POCKET_KEEP_FRAMES MAKE_FIGURES; do
    is_true "${!_b}" "$_b" || true
done

# SEED is interpolated into the Python source that drives aSAM, so it has to
# be a value that is safe AND valid there. Digits only is not enough: 007 is a
# syntax error as a Python literal, and numpy refuses a seed of 2**32 or more.
# Leading zeros are dropped; anything out of range is refused here, not two
# stages and an hour from now.
is_uint "$SEED" && [ "${#SEED}" -le 18 ] \
    || die "SEED must be a whole number from 0 to 4294967295 (got '$SEED')"
SEED=$((10#$SEED))
[ "$SEED" -le 4294967295 ] \
    || die "SEED must be a whole number from 0 to 4294967295 (got '$SEED')"

# --nv binds the host GPU stack into the container. Asking for it on a machine
# with no driver is a warning at best and a failure at worst, so a forced CPU
# run does not ask.
NV_FLAG="--nv"
[ "$DEVICE" = cpu ] && NV_FLAG=""

# A value shaped like a file path must name a file that exists. Without this
# check a mistyped path is handed on as if it were an accession code, and the
# run ends in a download error for a URL built out of the path.
PDB="$(absolute_if_file "$PDB")"
case "${PDB,,}" in
    */*|*.pdb|*.ent|*.cif)
        [ -f "$PDB" ] || die "structure file not found: $PDB" \
            "PDB takes an accession code (e.g. 2WGB) or the path to an existing .pdb file." ;;
esac

# Short tag for output names. Strips the directory and the .pdb suffix, so a
# local file path does not become part of any output name. Case-insensitive,
# to match pdb_tag_from() in run_pipeline.py exactly: if the two disagree, the
# launcher predicts filenames the pipeline never writes.
PDB_TAG=$(basename "$PDB")
case "${PDB_TAG,,}" in *.pdb) PDB_TAG="${PDB_TAG%.*}" ;; esac

# Stage 2 writes the selected chain to <tag>.pdb inside the job directory.
# These are the tags for which that name is one the pipeline writes for
# another purpose; an input so named would be overwritten, or would make the
# wild-type reference a second copy of the mutant.
case "${PDB_TAG,,}" in
    protein|sam2_input|wt_input|ensemble_output.top|wt_ensemble.top|ensemble_output|wt_ensemble)
        die "'$PDB_TAG' is a name this pipeline writes itself." \
            "Rename the input file and re-run." ;;
esac

# Lower-cased tag, NOT the raw $PDB: with a local .pdb path the raw value is a
# filesystem path, and every output name built from it would be nonsense.
PDB_LOWER="${PDB_TAG,,}"

JOBNAME="${JOBNAME:-${PDB_LOWER}_local}"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
WORKDIR="${JOBNAME}_${TIMESTAMP}"

# Overridable so the image can live somewhere other than beside this script.
# The name must match what pipeline_local.def builds and what the Zenodo
# record ships: pipeline_local.sif. Nothing anywhere builds a file called
# pipeline_local_openmm.sif.
CONTAINER="${CONTAINER:-${SCRIPT_DIR}/pipeline_local.sif}"
CONTAINER="$(absolute_if_file "$CONTAINER")"

# One list of what this run will use, printed by the dry run and written into
# the job directory, so the two can never disagree.
print_settings() {
    echo "PDB=$PDB"
    echo "PDB_TAG=$PDB_TAG"
    echo "PDB_LOWER=$PDB_LOWER"
    echo "CHAIN=$CHAIN"
    echo "DEVICE=$DEVICE"
    echo "NV_FLAG=$NV_FLAG"
    echo "SEED=$SEED"
    echo "JOBNAME=$JOBNAME"
    echo "WORKDIR=$WORKDIR"
    echo "CONTAINER=$CONTAINER"
    echo "FRAMES=$FRAMES"
    echo "TEMPERATURE=$TEMPERATURE"
    echo "BATCH=$BATCH"
    echo "TOP=$TOP"
    echo "MODE=$MODE"
    echo "STRATEGY=$STRATEGY"
    echo "MUTATION_SET=$MUTATION_SET"
    echo "MUTATE_THREADS=$MUTATE_THREADS"
    echo "RUN_WT_ENSEMBLE=$RUN_WT_ENSEMBLE"
    echo "RUN_CLUSTERING=$RUN_CLUSTERING"
    echo "N_CLUSTERS=$N_CLUSTERS"
    echo "PCA_DIM=$PCA_DIM"
    echo "POCKET_ANALYSIS=$POCKET_ANALYSIS"
    echo "POCKET_MIN_EXPLICIT=$POCKET_MIN_EXPLICIT"
    echo "POCKET_MIN_OVERLAP=$POCKET_MIN_OVERLAP"
    echo "POCKET_MAX_DIST=$POCKET_MAX_DIST"
    echo "POCKET_SPECIFICITY=$POCKET_SPECIFICITY"
    echo "POCKET_KEEP_FRAMES=$POCKET_KEEP_FRAMES"
    echo "POCKET_NPROC=$POCKET_NPROC"
    echo "POCKET_SCRATCH=$POCKET_SCRATCH"
    echo "MAKE_FIGURES=$MAKE_FIGURES"
    echo "FROM_ENVIRONMENT=$FROM_ENVIRONMENT"
}

# DRYRUN=1 prints the settings this invocation resolved to and exits, before
# anything is created, downloaded or executed. Use it to confirm that what you
# set on the command line is what the run will actually use. The test suite
# uses it too, so launcher behavior can be checked without a 15 GB image.
# Off-values are read the way every other boolean here is.
case "${DRYRUN:-}" in
    "") DRYRUN="" ;;
    *)  is_true "$DRYRUN" DRYRUN || DRYRUN="" ;;
esac
if [ -n "$DRYRUN" ]; then
    print_settings
    # DEVICE is printed as REQUESTED. The probe that turns "auto" into cuda or
    # cpu needs the container, which a dry run deliberately does not touch.
    echo "DEVICE_IS_REQUESTED=true"
    exit 0
fi

# ==============================================================================
# 4. Preflight
# ==============================================================================
if command -v apptainer &>/dev/null; then
    CONTAINER_RUNTIME="apptainer"
elif command -v singularity &>/dev/null; then
    CONTAINER_RUNTIME="singularity"
else
    die "neither Apptainer nor Singularity is installed." \
        "https://apptainer.org/docs/admin/main/installation.html"
fi

[ -f "$CONTAINER" ] || die "container image not found: $CONTAINER" \
    "cd ${SCRIPT_DIR} && sudo apptainer build pipeline_local.sif pipeline_local.def"

[ -d "$POCKET_SCRATCH" ] || die "POCKET_SCRATCH is not a directory: $POCKET_SCRATCH"

# A stale .sif fails here rather than three hours in. This script binds none
# of its own code into the container on purpose: a bind mount would silently
# mask a stale image with host files that a recipient of the .sif will not
# have.
echo "Verifying container payload..."
for REQUIRED in \
    /opt/conda/bin/python3 \
    /opt/pipeline/run_pipeline.py \
    /opt/pipeline/predict_cryptic_local.py \
    /opt/pipeline/cryptobank_model_loader.py \
    /opt/pipeline/esm_scanner.py \
    /opt/pipeline/openmm_mutate.py \
    /opt/pipeline/clean_structure.py \
    /opt/pipeline/make_report.py \
    /opt/pipeline/asam_cluster_analysis.py \
    /opt/pipeline/cryptic_pocket_analysis.py \
    /opt/pipeline/plot_cryptiscan.py \
    /opt/conda/envs/analysis/bin/fpocket \
    /opt/conda/envs/prep/bin/python3 \
    /opt/conda/envs/mutate/bin/python3 \
    /opt/models/esm1v_t33_650M_UR90S_1.pt \
    /opt/models/prot_t5_xl_uniref50_full_v2/cpt.pth \
    /opt/sam2_weights/weights/mdcath_1.0/nn.gen.pt
do
    if ! $CONTAINER_RUNTIME exec "$CONTAINER" test -r "$REQUIRED" 2>/dev/null; then
        die "$CONTAINER cannot read: $REQUIRED" \
            "The image is stale or was built from an older definition." \
            "cd ${SCRIPT_DIR} && sudo apptainer build pipeline_local.sif pipeline_local.def"
    fi
done

# The scripts in the image must understand the options this launcher passes.
# An image built before these options existed fails at Stage 1 with an
# argparse usage message; say what is actually wrong instead.
if ! $CONTAINER_RUNTIME exec "$CONTAINER" /opt/conda/bin/python3 \
        /opt/pipeline/run_pipeline.py --help 2>/dev/null | grep -q -- "--mutate_threads"; then
    die "this launcher is newer than the image at $CONTAINER." \
        "The image's run_pipeline.py does not know --device / --mutate_threads." \
        "Rebuild the image from pipeline_local.def, or download the matching" \
        "launcher and image together from the Zenodo record."
fi
echo "Container payload OK."

# ==============================================================================
# 4b. Resolve DEVICE once, here, and pass the answer to every stage
# ==============================================================================
# torch.cuda.is_available() is true whenever a device merely enumerates. A card
# whose compute capability the pinned torch build has no cubin for enumerates
# perfectly and then fails on the first kernel launch, several minutes into a
# stage. The only honest test is to launch one.
if [ "$DEVICE" = auto ]; then
    # The probe's stderr is kept so a fallback can say why. If no temporary
    # file can be made the probe still runs; only the reason is lost.
    PROBE_ERR="$(mktemp 2>/dev/null)" || PROBE_ERR=""
    [ -n "$PROBE_ERR" ] || PROBE_ERR=/dev/null
    if $CONTAINER_RUNTIME exec $NV_FLAG "$CONTAINER" /opt/conda/bin/python3 -c '
import sys
try:
    import torch
    if not torch.cuda.is_available():
        sys.stderr.write("no CUDA device is available to torch\n")
        sys.exit(1)
    (torch.zeros(1, device="cuda") + 1).cpu()   # force a real kernel launch
except Exception as e:
    sys.stderr.write("GPU probe failed: %s\n" % e)
    sys.exit(1)
sys.exit(0)
' 2>"$PROBE_ERR"; then
        DEVICE=cuda
        echo "Device: GPU probe passed; using cuda."
    else
        DEVICE=cpu
        NV_FLAG=""
        echo "Device: no usable GPU (absent, or its architecture is not in this"
        echo "        torch build). Falling back to CPU. Every stage still runs."
        # Without this, a 100x slowdown has no recorded cause, and a broken
        # container exec looks identical to a missing GPU.
        if [ -s "$PROBE_ERR" ]; then
            echo "        reason: $(tr '\n' ' ' < "$PROBE_ERR" | cut -c1-300)"
        fi
    fi
    [ "$PROBE_ERR" = /dev/null ] || rm -f "$PROBE_ERR"
fi

# The default of 2000 frames is sized for a GPU. On CPU an ensemble costs on
# the order of two minutes per frame, and there are two of them.
if [ "$DEVICE" = cpu ] && [ "$FRAMES" -gt 50 ]; then
    echo "WARNING: FRAMES=$FRAMES on CPU. At roughly two minutes per frame that is"
    echo "         about $(( FRAMES * 2 / 60 )) hours for EACH of the two ensembles."
    echo "         Stop now and set FRAMES lower if that is not what you intend."
fi

mkdir -p "$WORKDIR" || die "could not create the job directory $WORKDIR"

# A local .pdb must be visible from INSIDE the container, and apptainer's
# default binds do not cover an arbitrary path such as /data/structures. Copy
# the input into the job directory, which is under $PWD and therefore always
# visible, and point the pipeline at the copy.
#
# The copy goes into a SUBDIRECTORY, never $WORKDIR itself: $WORKDIR/<tag>.pdb
# is where Stage 2 writes the selected chain, and Stage 2 skips its work when
# that file already exists. A copy placed there would be mistaken for the
# curated chain, and the raw file -- every chain, waters, ligands -- would
# flow into every later stage with no error.
PDB_GIVEN="$PDB"
if [ -f "$PDB" ]; then
    mkdir -p "$WORKDIR/input"
    STAGED="$WORKDIR/input/$(basename "$PDB")"
    cp "$PDB" "$STAGED" || die "could not stage $PDB"
    echo "Staged local structure: $PDB -> $STAGED"
    PDB="$STAGED"
fi

# What this run used, inside the job directory and therefore inside the
# archive. The terminal log is not part of what gets shipped; without this
# file the seed and the device of a published result are recorded nowhere.
write_settings() {
    {
        echo "# CryptiScan run settings. DEVICE and CHAIN are the values that"
        echo "# actually ran (after the GPU probe and after chain auto-selection)."
        print_settings
        echo "PDB_GIVEN=$PDB_GIVEN"
        echo "STARTED=$TIMESTAMP"
    } > "$WORKDIR/run_settings.txt"
}
write_settings

# Stages that fail after this point do not stop the run -- whatever was
# produced is still reported and archived -- but they are remembered, listed
# at the end, and reflected in the exit status.
FAILED_STAGES=()
stage_failed() { FAILED_STAGES+=("$1"); echo "FAILED: $1"; }

echo "=========================================================="
echo " CryptiScan (local / offline)"
echo " PDB: $PDB_GIVEN   Chain: $CHAIN   Mutations: $TOP   Set: $MUTATION_SET"
echo " Ensembles: 2 x $FRAMES frames at ${TEMPERATURE} K   Seed: $SEED"
echo " Device: $DEVICE   Mutagenesis threads: $MUTATE_THREADS"
echo " Workdir: $WORKDIR"
echo " Taken from the environment: ${FROM_ENVIRONMENT:-nothing (all defaults)}"
echo "=========================================================="

# ==============================================================================
# STAGES 1-6: curate -> crypticity -> ESM-1v -> mutagenesis -> validate
# ==============================================================================
echo
echo "### Stages 1-6: curation, crypticity, ESM-1v scan, mutagenesis"
$CONTAINER_RUNTIME exec $NV_FLAG \
    --env PROT_T5_MODEL="/opt/models/prot_t5_xl_uniref50_full_v2" \
    "$CONTAINER" /opt/conda/bin/python3 /opt/pipeline/run_pipeline.py \
        --pdb "$PDB" \
        --chain "$CHAIN" \
        --device "$DEVICE" \
        --top "$TOP" \
        --strategy "$STRATEGY" \
        --mode "$MODE" \
        --workdir "$WORKDIR" \
        --esm_model /opt/models/esm1v_t33_650M_UR90S_1.pt \
        --scraper /opt/pipeline/predict_cryptic_local.py \
        --esm_script /opt/pipeline/esm_scanner.py \
        --mutate_script /opt/pipeline/openmm_mutate.py \
        --prep_script /opt/pipeline/clean_structure.py \
        --mutation_set "$MUTATION_SET" \
        --mutate_threads "$MUTATE_THREADS" \
        --esm_python /opt/conda/bin/python3 \
        --prep_python /opt/conda/envs/prep/bin/python3 \
        --mutate_python /opt/conda/envs/mutate/bin/python3 \
        --scraper_python /opt/conda/bin/python3 \
        --check_numbering

if [ $? -ne 0 ]; then
    echo "ERROR: stages 1-6 failed. See the output above."
    echo "       Partial results are in $(pwd)/$WORKDIR/"
    exit 1
fi

# ==============================================================================
# Resolve the manifest, and with it the chain that was actually used
# ==============================================================================
# Stage 8 and Stage 10 both pass --chain of their own, and with CHAIN=auto the
# chain is not known until Stage 2 has looked inside the file. The manifest is
# where run_pipeline.py records what it settled on.
RESIDUES_JSON="$WORKDIR/${PDB_TAG}_manifest.json"
[ -f "$RESIDUES_JSON" ] || RESIDUES_JSON="$WORKDIR/${PDB_LOWER}_manifest.json"

if [ "$CHAIN" = auto ]; then
    RESOLVED=""
    if [ -f "$RESIDUES_JSON" ]; then
        RESOLVED=$($CONTAINER_RUNTIME exec "$CONTAINER" /opt/conda/bin/python3 -c \
            'import json,sys; print(json.load(open(sys.argv[1])).get("chain",""))' \
            "$RESIDUES_JSON" 2>/dev/null)
    fi
    if [ -n "$RESOLVED" ] && [ "$RESOLVED" != auto ]; then
        CHAIN="$RESOLVED"
        echo "Resolved chain: $CHAIN  (selected automatically in Stage 2)"
    else
        echo "ERROR: CHAIN=auto, but the chain Stage 2 selected could not be read"
        echo "       back from $RESIDUES_JSON. Re-run with CHAIN set explicitly."
        echo "       Partial results are in $(pwd)/$WORKDIR/"
        exit 1
    fi
fi

# Without a manifest (an explicit chain, and a pipeline that wrote none) the
# crypticity ranking is the only record of the residues.
if [ ! -f "$RESIDUES_JSON" ]; then
    RESIDUES_JSON="$WORKDIR/${PDB_TAG}_${CHAIN}_cryptic.json"
    [ -f "$RESIDUES_JSON" ] || RESIDUES_JSON="$WORKDIR/${PDB_LOWER}_${CHAIN}_cryptic.json"
fi
write_settings          # now with the chain that actually ran

# ==============================================================================
# STAGE 7: mutant ensemble
# ==============================================================================
if [ ! -f "$WORKDIR/sam2_input.pdb" ]; then
    echo "ERROR: $WORKDIR/sam2_input.pdb was not produced."
    echo "       Partial results are in $(pwd)/$WORKDIR/"
    exit 1
fi
cp "$WORKDIR/sam2_input.pdb" "$WORKDIR/protein.pdb"

# aSAM exposes no seed argument (checked against the pinned commit: its
# argparse has -n, -b, -T, -d, --config, --data_dir and friends, and the module
# touches no RNG of its own). So the seed is set in the interpreter that calls
# it. torch.manual_seed covers CPU and every CUDA device; numpy and random are
# seeded too in case any dependency reaches for them. Measured: with this in
# place two runs produce bit-identical coordinates, and a different seed
# produces a different ensemble (tests/container/check_ensemble_seed.sh).
SAM_ENTRY="import torch, random, numpy
torch.manual_seed($SEED)
random.seed($SEED)
numpy.random.seed($SEED)
from sam.scripts.generate_ensemble import main
main()"

echo
echo "### Stage 7: aSAM ensemble, MUTANT ($FRAMES frames at ${TEMPERATURE} K, seed $SEED)"
$CONTAINER_RUNTIME exec $NV_FLAG \
    --env SAM_WEIGHTS_PATH="/opt/sam2_weights" \
    "$CONTAINER" /opt/conda/bin/python3 -c "$SAM_ENTRY" \
        --config mdcath \
        -i "$WORKDIR/protein.pdb" \
        -o "$WORKDIR/ensemble_output" \
        --data_dir "/opt/sam2_weights" \
        -n "$FRAMES" -b "$BATCH" -T "$TEMPERATURE" -d "$DEVICE"

if [ -f "$WORKDIR/ensemble_output.top.pdb" ] && [ -f "$WORKDIR/ensemble_output.traj.dcd" ]; then
    echo "Mutant ensemble complete."
else
    stage_failed "Stage 7: the mutant ensemble was not produced"
fi

# ==============================================================================
# STAGE 8: wild-type reference ensemble
# ==============================================================================
# The wild type is the chain as it left Stage 2, before mutagenesis. Settings MUST
# match Stage 7 exactly or the comparison is void.
WT_CHAIN_PDB="$WORKDIR/${PDB_LOWER}.pdb"

if is_true "$RUN_WT_ENSEMBLE"; then
    echo
    echo "### Stage 8: aSAM ensemble, WILD TYPE (same settings)"
    if [ ! -f "$WT_CHAIN_PDB" ]; then
        stage_failed "Stage 8: $WT_CHAIN_PDB not found, so there is no wild-type reference"
    else
        $CONTAINER_RUNTIME exec \
            "$CONTAINER" /opt/conda/envs/prep/bin/python3 \
            /opt/pipeline/clean_structure.py \
                --mode extract --pdb "$WT_CHAIN_PDB" --chain "$CHAIN" \
                --output "$WORKDIR/wt_input.pdb"

        $CONTAINER_RUNTIME exec $NV_FLAG \
            --env SAM_WEIGHTS_PATH="/opt/sam2_weights" \
            "$CONTAINER" /opt/conda/bin/python3 -c "$SAM_ENTRY" \
                --config mdcath \
                -i "$WORKDIR/wt_input.pdb" \
                -o "$WORKDIR/wt_ensemble" \
                --data_dir "/opt/sam2_weights" \
                -n "$FRAMES" -b "$BATCH" -T "$TEMPERATURE" -d "$DEVICE"

        if [ -f "$WORKDIR/wt_ensemble.top.pdb" ] && [ -f "$WORKDIR/wt_ensemble.traj.dcd" ]; then
            echo "Wild-type reference ensemble complete."
        else
            stage_failed "Stage 8: the wild-type ensemble was not produced; Stage 10 has no reference"
        fi
    fi
fi

# ==============================================================================
# STAGE 9: clustering
# ==============================================================================
# Must run BEFORE the report: make_report.py reads ensemble_clusters/cluster_meta.sh.
if is_true "$RUN_CLUSTERING" && [ -f "$WORKDIR/ensemble_output.top.pdb" ]; then
    echo
    echo "### Stage 9: clustering the mutant ensemble (k=$N_CLUSTERS, $PCA_DIM PCs)"
    $CONTAINER_RUNTIME exec \
        "$CONTAINER" /opt/conda/envs/prep/bin/python3 \
        /opt/pipeline/asam_cluster_analysis.py \
            "$WORKDIR/ensemble_output.top.pdb" \
            "$WORKDIR/ensemble_output.traj.dcd" \
            "$WORKDIR/ensemble_output.top.pdb" \
            "$WORKDIR/ensemble_clusters" \
            "$N_CLUSTERS" "$PCA_DIM" \
        || stage_failed "Stage 9: clustering"
fi

# ==============================================================================
# STAGE 10: cryptic pocket quantification
# ==============================================================================
# Runs BEFORE the report and the archive, so both pick up its output.
#
# Residues come from the MANIFEST, not the raw crypticity JSON. The pipeline
# walks down the ranking past residues whose wild type is already charged or
# polar, so the residues actually mutated are NOT the top-N by score. The
# manifest records which ones were mutated; the cryptic JSON does not.
#
# --source-pdb is the WILD-TYPE chain, never sam2_input.pdb: the mutant's
# residue names no longer match the Stage 4 prediction, so the identity check
# would correctly reject it. Mutagenesis preserves numbering and residue order, so
# the wild-type chain maps both ensembles.
if is_true "$POCKET_ANALYSIS" && [ -f "$WORKDIR/ensemble_output.top.pdb" ]; then
    echo
    echo "### Stage 10: quantifying the cryptic pocket"

    SPEC_ARGS=()
    is_true "$POCKET_SPECIFICITY" || SPEC_ARGS=(--no-specificity)
    KEEP_ARGS=()
    is_true "$POCKET_KEEP_FRAMES" && KEEP_ARGS=(--keep-frames)

    if [ ! -f "$RESIDUES_JSON" ]; then
        stage_failed "Stage 10: neither the manifest nor the crypticity ranking was found"
    elif [ ! -f "$WT_CHAIN_PDB" ]; then
        stage_failed "Stage 10: $WT_CHAIN_PDB not found"
    else
        # Arrays, not strings: a space or glob character in JOBNAME would
        # word-split an unquoted "$WT_ARGS" and corrupt both paths.
        WT_ARGS=()
        if [ -f "$WORKDIR/wt_ensemble.top.pdb" ]; then
            WT_ARGS=(--wt-top "$WORKDIR/wt_ensemble.top.pdb"
                     --wt-dcd "$WORKDIR/wt_ensemble.traj.dcd")
        fi

        # The scratch directory is useless unless the container can see it.
        # Default binds cover /tmp and $HOME; anything else is bound here.
        SCRATCH_BIND=()
        if ! $CONTAINER_RUNTIME exec "$CONTAINER" test -d "$POCKET_SCRATCH" 2>/dev/null; then
            SCRATCH_BIND=(--bind "$POCKET_SCRATCH")
        fi

        $CONTAINER_RUNTIME exec "${SCRATCH_BIND[@]}" \
            --env TMPDIR="$POCKET_SCRATCH" \
            "$CONTAINER" /opt/conda/bin/python3 /opt/pipeline/cryptic_pocket_analysis.py \
                --mutant-top "$WORKDIR/ensemble_output.top.pdb" \
                --mutant-dcd "$WORKDIR/ensemble_output.traj.dcd" \
                "${WT_ARGS[@]}" \
                --residues-json "$RESIDUES_JSON" \
                --source-pdb "$WT_CHAIN_PDB" \
                --chain "$CHAIN" \
                --outdir "$WORKDIR/pocket_analysis" \
                --min-explicit "$POCKET_MIN_EXPLICIT" \
                --min-overlap "$POCKET_MIN_OVERLAP" \
                --max-dist "$POCKET_MAX_DIST" \
                "${SPEC_ARGS[@]}" \
                "${KEEP_ARGS[@]}" \
                --fpocket /opt/conda/envs/analysis/bin/fpocket \
                --nproc "$POCKET_NPROC" \
            || stage_failed "Stage 10: pocket quantification"
    fi
fi

# ==============================================================================
# STAGE 11: figures and statistics
# ==============================================================================
if is_true "$MAKE_FIGURES" && [ -f "$WORKDIR/pocket_analysis/mutant_pocket.csv" ]; then
    echo
    echo "### Stage 11: figures"
    CLUSTERS_JSON="$WORKDIR/ensemble_clusters/clustering/cluster_representatives.json"
    CLUS_ARGS=()
    [ -f "$CLUSTERS_JSON" ] && CLUS_ARGS=(--clusters "$CLUSTERS_JSON")

    # The per-residue tables are written in the generative model's own
    # numbering, which starts at zero. Handing the plotter the curated chain
    # lets it label the residue axes the way the deposited model numbers them,
    # which is the numbering the rest of the run reports. Without the file the
    # figures fall back to the internal index.
    NUM_ARGS=()
    [ -f "$WT_CHAIN_PDB" ] && NUM_ARGS=(--numbering "$WT_CHAIN_PDB")

    $CONTAINER_RUNTIME exec \
        "$CONTAINER" /opt/conda/bin/python3 /opt/pipeline/plot_cryptiscan.py \
            --indir "$WORKDIR/pocket_analysis" \
            "${CLUS_ARGS[@]}" \
            "${NUM_ARGS[@]}" \
            --outdir "$WORKDIR/figures" \
            --label "$PDB_TAG chain $CHAIN" \
        || stage_failed "Stage 11: figures (the CSVs are intact)"
fi

# ==============================================================================
# STAGE 12: report and archive
# ==============================================================================
echo
echo "### Stage 12: report"
$CONTAINER_RUNTIME exec "$CONTAINER" /opt/conda/bin/python3 /opt/pipeline/make_report.py \
    --workdir "$WORKDIR" \
    --jobname "$JOBNAME" \
    --container "$(basename "$CONTAINER")" \
    || stage_failed "Stage 12: run report"

ZIP_FILE="${WORKDIR}.zip"
echo "Compressing into ${ZIP_FILE}..."
ARCHIVE_RC=1
if command -v zip &>/dev/null; then
    zip -r "${ZIP_FILE}" "${WORKDIR}" > /dev/null
    ARCHIVE_RC=$?
else
    $CONTAINER_RUNTIME exec "$CONTAINER" /opt/conda/bin/python3 -m zipfile -c "${ZIP_FILE}" "${WORKDIR}"
    ARCHIVE_RC=$?
fi

# The job directory is deleted only once the archive is known good. Testing
# [ -f ] alone is not enough: zip exits non-zero having written a VALID archive
# that is missing unreadable files, and a truncated write leaves a file that
# exists but will not open. Either way the originals -- including both
# ensembles -- would be gone.
ARCHIVE_OK=false
if [ "$ARCHIVE_RC" -eq 0 ] && [ -s "${ZIP_FILE}" ]; then
    if $CONTAINER_RUNTIME exec "$CONTAINER" /opt/conda/bin/python3 -c \
        'import sys,zipfile; sys.exit(0 if zipfile.is_zipfile(sys.argv[1]) and zipfile.ZipFile(sys.argv[1]).testzip() is None else 1)' \
        "${ZIP_FILE}" 2>/dev/null; then
        ARCHIVE_OK=true
    fi
fi

if [ "$ARCHIVE_OK" = true ]; then
    echo "Archive created and verified: ${ZIP_FILE}"
    rm -rf "${WORKDIR}"
else
    echo "WARNING: the archive is missing or did not verify (exit $ARCHIVE_RC)."
    echo "         KEEPING ${WORKDIR}/ -- nothing has been deleted."
    # A file that looks like the archive but is not one must not be left
    # beside the real results for someone to trust later.
    rm -f "${ZIP_FILE}"
    FAILED_STAGES+=("Stage 12: the archive could not be created or verified")
fi

echo "=========================================================="
if [ "$ARCHIVE_OK" = true ]; then
    echo " Archive: $(pwd)/${ZIP_FILE}"
else
    echo " Results (NOT archived): $(pwd)/${WORKDIR}/"
fi
if [ ${#FAILED_STAGES[@]} -eq 0 ]; then
    echo " Done. Every stage completed."
    echo "=========================================================="
    exit 0
fi
echo " Finished, but NOT every stage completed:"
for _f in "${FAILED_STAGES[@]}"; do
    echo "   - $_f"
done
echo "=========================================================="
exit 2
