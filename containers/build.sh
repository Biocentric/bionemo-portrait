#!/usr/bin/env bash
# Build the GPU model images as Singularity/Apptainer SIFs for sm_120.
#
# Run on the DEPLOYMENT box (hephaestus — has Apptainer + the RTX 5070 Ti).
# Building needs internet (pulls the CUDA base + wheels) and ~30–60 min per
# image the first time. The resulting *.sif live next to this script and are
# picked up by the pipeline via `--sif_dir` (defaults to containers/).
#
#   ./build.sh            # build all
#   ./build.sh evo2       # build just one
#
# Requires: apptainer (or singularity) >= 1.1, ~40 GB free disk, fakeroot or
# `--build` privileges. Nothing here needs a GPU to BUILD; it needs one to RUN.
set -euo pipefail
cd "$(dirname "$0")"

ENGINE="$(command -v apptainer || command -v singularity)"
[ -n "$ENGINE" ] || { echo "apptainer/singularity not found"; exit 1; }

TOOLS=("${@:-evo2 esmfold colabfold boltz2 diffdock}")
# shellcheck disable=SC2206
TOOLS=(${TOOLS[@]})

for t in "${TOOLS[@]}"; do
    def="$t/$t.def"
    sif="$t.sif"
    [ -f "$def" ] || { echo "no def for $t ($def)"; continue; }
    echo "=== building $sif from $def ==="
    "$ENGINE" build --fakeroot "$sif" "$def"
    echo "=== built $sif ==="
done

echo "Done. Point the pipeline at these with -profile singularity --sif_dir $(pwd)"
