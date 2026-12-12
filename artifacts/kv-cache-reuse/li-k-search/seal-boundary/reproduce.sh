#!/bin/sh
# Run from the repository root. OUT must be a new caller-supplied output directory.
set -eu
D=$(cd "$(dirname "$0")" && pwd)
OUT=${1:?supply an output directory}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
PY=${PY:-../native-capture-venv/bin/python}
# Keep the virtual environment's interpreter symlink when making the path absolute.
case "$PY" in
    /*) ;;
    *) PY="$PWD/$PY" ;;
esac
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
(cd "$D" && sha256sum --quiet -c policy.sha256 && sha256sum --quiet -c dependencies.sha256)
if [ -n "${SNAPSHOT:-}" ]; then
    mkdir -p "$OUT/capture"
    "$PY" -B "$D/capture_boundary.py" --snapshot "$SNAPSHOT" --output "$OUT/capture" > "$OUT/capture/execution.log"
    CAPTURE="$OUT/capture"
    cmp "$D/capture/manifest.json" "$CAPTURE/manifest.json"
else
    CAPTURE="$D/capture"
fi
SHA=$(sha256sum "$CAPTURE/manifest.json" | cut -d ' ' -f 1)
"$PY" -B "$D/schedule.py" "$CAPTURE" "$SHA" "$OUT/overlap.json"
cmp "$D/overlap.json" "$OUT/overlap.json"
for L in 0 13 27; do
    "$PY" -B "$D/fine_calls.py" "$CAPTURE" "$SHA" "$L" "$OUT/results" > "$OUT/fine-$L.log"
    "$PY" -B "$D/full_calls.py" "$CAPTURE" "$SHA" "$L" "$OUT/results" > "$OUT/full-$L.log"
    TAG=$(printf '%02d' "$L")
    FULL="$OUT/results/layer-$TAG/full"
    "$PY" -B "$D/frame_bundle.py" "$FULL/whole-frames.bundle" --pack-from "$FULL" --compare-with "$FULL" --receipt "$FULL/bundle.json"
    "$PY" -B "$D/verify_artifacts.py" "$CAPTURE" "$SHA" "$OUT/results" "$L" "$OUT/results/layer-$TAG/author-check.json"
done
"$PY" -B "$D/account_boundary.py" "$OUT/results" "$CAPTURE" "$OUT/overlap.json" "$OUT"
for NAME in calls.csv lifecycle.csv cumulative.csv resources.csv summary.json boundaries.json build-ledgers.json; do
    cmp "$D/$NAME" "$OUT/$NAME"
done
(cd "$D" && find results -type f ! -name allocations.json | sort) | while IFS= read -r name; do
    cmp "$D/$name" "$OUT/$name"
done
