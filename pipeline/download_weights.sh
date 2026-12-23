#!/bin/bash
# Download CryptiScan model weights (~15 GB total).
# Run once after cloning:  bash download_weights.sh
# --skip-prot-t5 omits the ProtT5 weights. The pipeline in this repository
# NEEDS them: they are what scores crypticity. Use it only when assembling a
# variant that gets its crypticity scores from somewhere else.
# --bioemu ALSO downloads the BioEmu2 checkpoint (2.0 GB), which only the
# BioEmu2 image (pipeline_local_bioemu.def) uses. Without the flag this script
# fetches exactly what it always has.
# Requires: wget, unzip, sha256sum
#
# Every file is checked against SHA256SUMS, which lists the weights the
# published image was built from. This matters because the failure these
# downloads actually suffer is truncation, not absence: 15 GB over a CDN,
# and a half-written file left by an interrupted run looks exactly like a
# finished one. Each file is therefore written to a .part name and only
# moved into place once its hash matches, a file already present is
# re-verified rather than trusted, and one that fails is fetched again.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEST="${SCRIPT_DIR}/required_files_weights"

SKIP_PROT_T5=0
BIOEMU=0
for arg in "$@"; do
    case "$arg" in
        --skip-prot-t5) SKIP_PROT_T5=1 ;;
        --bioemu) BIOEMU=1 ;;
        -h|--help)
            echo "Usage: bash download_weights.sh [--skip-prot-t5] [--bioemu]"
            echo "Downloads model weights into required_files_weights/."
            echo "  --skip-prot-t5   Skip ProtT5 weights. The resulting image CANNOT"
            echo "                   score crypticity, so it cannot run this pipeline."
            echo "  --bioemu         Also download the BioEmu2 checkpoint (2.0 GB),"
            echo "                   needed only to build pipeline_local_bioemu.sif."
            exit 0 ;;
        *) echo "Unknown option: $arg (try --help)"; exit 1 ;;
    esac
done

for tool in wget unzip sha256sum; do
    command -v "$tool" &>/dev/null || { echo "ERROR: '$tool' is not installed."; exit 1; }
done

SUMS="${SCRIPT_DIR}/SHA256SUMS"
if [ ! -f "$SUMS" ]; then
    echo "ERROR: $SUMS is missing, so downloads cannot be verified."
    echo "       It ships with the repository; re-clone, or fetch the weights"
    echo "       from the Zenodo archive instead."
    exit 1
fi

# Expected hash for a path relative to required_files_weights/, or "" if the
# file is not listed.
expected_sum() {
    awk -v want="$1" '$1 !~ /^#/ && $2 == want {print $1; exit}' "$SUMS"
}

# Verify one file. Returns 0 if it matches, 1 if it does not, 2 if unlisted.
verify() {
    local path="$1" rel="$2" want got
    want="$(expected_sum "$rel")"
    [ -n "$want" ] || return 2
    got="$(sha256sum "$path" | cut -d" " -f1)"
    [ "$got" = "$want" ]
}

mkdir -p "$DEST"

# Download a file. Skips if it already exists and is non-empty.
fetch() {
    local url="$1" out="$2" label="$3"
    local rel="${out#${DEST}/}"
    mkdir -p "$(dirname "$out")"

    if [ -f "$out" ] && [ -s "$out" ]; then
        if verify "$out" "$rel"; then
            echo "  [ok] $label (already present, hash verified)"
            return 0
        elif [ $? -eq 2 ]; then
            echo "  [skip] $label (already present; NOT LISTED in SHA256SUMS,"
            echo "         so it could not be verified)"
            return 0
        fi
        echo "  [stale] $label is present but does not match SHA256SUMS;"
        echo "          re-downloading."
        rm -f "$out"
    fi

    local attempt wait_time part="${out}.part"
    for attempt in 1 2 3; do
        echo "  [downloading] $label (attempt $attempt/3)"
        rm -f "$part"
        if wget --show-progress --max-redirect=10 --tries=1 \
                --connect-timeout=30 --read-timeout=300 -O "$part" "$url"; then
            if verify "$part" "$rel"; then
                mv -f "$part" "$out"
                echo "  [ok] $label (hash verified)"
                sleep 3        # be gentle with the CDN
                return 0
            elif [ $? -eq 2 ]; then
                mv -f "$part" "$out"
                echo "  [done] $label (NOT LISTED in SHA256SUMS, unverified)"
                sleep 3
                return 0
            fi
            echo "  [bad] $label downloaded but the hash does not match."
        fi
        wait_time=$((attempt * ${WEIGHTS_RETRY_DELAY:-20}))
        [ "$attempt" -lt 3 ] && [ "$wait_time" -gt 0 ] \
            && { echo "  [retry] waiting ${wait_time}s ..."; sleep "$wait_time"; }
    done

    rm -f "$part"
    echo "  ERROR: could not obtain a good copy of $label after 3 attempts."
    echo "  URL: $url"
    echo "  If this persists the upstream file may have changed; compare against"
    echo "  SHA256SUMS, or take the weights from the Zenodo archive instead."
    exit 1
}

echo "========================================="
echo " CryptiScan — downloading model weights"
echo " Destination: $DEST"
echo "========================================="

# --- 1. ESM-1v (7.3 GB) ---
echo ""
echo "[1/3] ESM-1v (7.3 GB)"
fetch "https://dl.fbaipublicfiles.com/fair-esm/models/esm1v_t33_650M_UR90S_1.pt" \
      "${DEST}/esm1v_t33_650M_UR90S_1.pt" \
      "esm1v_t33_650M_UR90S_1.pt"

# --- 2. ProtT5 + classifier head (6.8 GB) ---
echo ""
echo "[2/3] ProtT5 + classifier head (6.8 GB)"
if [ "$SKIP_PROT_T5" -eq 1 ]; then
    echo "  [skip] --skip-prot-t5 given: NOT downloading ProtT5."
    echo "         WARNING: an image built without these weights cannot run"
    echo "         the crypticity stage, and so cannot run the pipeline."
else
    HF_BASE="https://huggingface.co/ThorbenF/prot_t5_xl_uniref50_full_v2/resolve/main"
    PT5="${DEST}/prot_t5_xl_uniref50_full_v2"
    for f in model.safetensors cpt.pth spiece.model config.json \
             tokenizer_config.json special_tokens_map.json added_tokens.json; do
        fetch "${HF_BASE}/${f}" "${PT5}/${f}" "prot_t5/${f}"
    done
fi

# --- 3. aSAM / SAM2 weights (1.0 GB) ---
echo ""
echo "[3/3] aSAM / SAM2 weights (1.0 GB)"
SAM_DIR="${DEST}/sam2_weights"
if [ -f "${SAM_DIR}/weights/mdcath_1.0/nn.gen.pt" ]; then
    echo "  [skip] sam2_weights (already extracted)"
else
    ZIP="${SAM_DIR}/mdcath_1.0.zip"
    fetch "https://github.com/giacomo-janson/sam2/releases/download/data-1.0/mdcath_1.0.zip" \
          "$ZIP" "mdcath_1.0.zip"
    echo "  [unzipping] sam2_weights..."
    mkdir -p "${SAM_DIR}/weights"
    unzip -q -o "$ZIP" -d "${SAM_DIR}/weights"
    rm -f "$ZIP"
fi

# These arrive inside an archive rather than as downloads, so they are checked
# after extraction.
for f in nn.gen.pt nn.enc.pt nn.dec.pt; do
    target="${SAM_DIR}/weights/mdcath_1.0/${f}"
    rel="${target#${DEST}/}"
    if [ -f "$target" ]; then
        if verify "$target" "$rel"; then
            echo "  [ok] sam2/${f} (hash verified)"
        elif [ $? -eq 2 ]; then
            echo "  [skip] sam2/${f} (not listed in SHA256SUMS)"
        else
            echo "  ERROR: sam2/${f} does not match SHA256SUMS after extraction."
            exit 1
        fi
    fi
done

# --- BioEmu2 checkpoint (2.0 GB), only with --bioemu ---
# Pinned to a revision of the Hugging Face repository rather than "main", so
# the URL names one immutable file. BioEmu2 loads a local checkpoint only if
# config.yaml sits in the same directory, hence the layout.
if [ "$BIOEMU" -eq 1 ]; then
    echo ""
    echo "[+] BioEmu2 checkpoint (2.0 GB)"
    BIOEMU_REV="dd4b0c1b69984b68edcb6200a544213be4d75242"
    BIOEMU_BASE="https://huggingface.co/microsoft/bioemu2/resolve/${BIOEMU_REV}/checkpoints/bioemu2-preview"
    BIOEMU_DIR="${DEST}/bioemu2_weights/bioemu2-preview"
    for f in config.yaml checkpoint.ckpt; do
        fetch "${BIOEMU_BASE}/${f}" "${BIOEMU_DIR}/${f}" "bioemu2/${f}"
    done
fi

# Make everything readable (needed for container builds).
chmod -R u+rwX,go+rX,go-w "$DEST" 2>/dev/null || true

echo ""
echo "========================================="
echo " Done! All weights downloaded."
echo ""
echo " Next: build the container image:"
echo "   cd ${SCRIPT_DIR}"
echo "   apptainer build --fakeroot pipeline_local.sif pipeline_local.def"
echo "   (or with sudo, if your site does not allow --fakeroot)"
if [ "$BIOEMU" -eq 1 ]; then
echo ""
echo " BioEmu2 variant (GPU required for the ensemble stages):"
echo "   apptainer build --fakeroot pipeline_local_bioemu.sif pipeline_local_bioemu.def"
fi
if [ "$SKIP_PROT_T5" -eq 1 ]; then
echo ""
echo " NOTE: you passed --skip-prot-t5, so the ProtT5 weights are missing and"
echo "       the build will fail its own checks. Re-run without that flag."
fi
echo "========================================="
