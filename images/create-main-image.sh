#!/usr/bin/env bash
# Reproduces the README main image (kerr_black_hole_with_stars.png):
# a near-extremal Kerr black hole (a/M = 0.998; here a = 0.499 with r_s = 1) with
# a pure physical Novikov-Thorne Planck volumetric accretion disc (11500 K,
# 4D periodic cylindrical fBM) in front of the real Gaia DR3 star field, graded
# with multi-scale bloom and a luminance-preserving ACES tone map.
#
# The star field is the real Gaia DR3 catalogue (G <= 12). It is NOT checked into
# the repository; this script downloads it to data/gaia_mag12.parquet on first
# use via scripts/gaia/download.py.
#
# Usage:  images/create-main-image.sh [output.png]
#   WIDTH/HEIGHT env vars override the resolution (default 1920x1080).
#   EXPOSURE/BLOOM override the grade (defaults 0.65 / 0.16); set WHITE to pin
#   an explicit linear white point instead of the 99th-percentile auto white.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_ROOT"

CATALOGUE="data/gaia_mag12.parquet"
SCENE="images/kerr-hero-physical-2026-12-05.toml"
OUTPUT="${1:-kerr_black_hole_with_stars.png}"
WIDTH="${WIDTH:-1920}"
HEIGHT="${HEIGHT:-1080}"
EXPOSURE="${EXPOSURE:-0.65}"
BLOOM="${BLOOM:-0.16}"
WHITE="${WHITE:-}"

if [ ! -f "$CATALOGUE" ]; then
    echo "Downloading Gaia DR3 (G <= 12) star catalogue to $CATALOGUE ..."
    uv run --group gaia scripts/gaia/download.py download \
        --max-magnitude 12 --output "$CATALOGUE"
fi

HDR="$(mktemp -t kerr-main-image-XXXXXX).hdr"
trap 'rm -f "$HDR" "$HDR.render.toml"' EXIT

cargo build --release

# Render a linear HDR (writing .hdr bypasses the in-engine tone map), then grade.
./target/release/gr_raytracer \
    --width="$WIDTH" --height="$HEIGHT" --fov=46 \
    --camera-position=-17,0,2.2 --theta=-3.05 --phi=0.0 --psi=0.18 \
    --max-steps=200000 --verify-accuracy=1000 \
    --config-file "$SCENE" \
    render --filename="$HDR"

GRADE_ARGS=(--exposure "$EXPOSURE" --bloom "$BLOOM")
if [ -n "$WHITE" ]; then
    GRADE_ARGS+=(--white "$WHITE")
fi

uv run scripts/grade.py "$HDR" "$OUTPUT" "${GRADE_ARGS[@]}"

echo "Wrote $OUTPUT (${WIDTH}x${HEIGHT})"
