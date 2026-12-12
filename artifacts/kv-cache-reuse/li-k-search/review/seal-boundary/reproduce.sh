#!/bin/sh
# Run from the repository root. The last two arguments can identify the original physical files and a completed subject run.
set -eu
R=artifacts/kv-cache-reuse/li-k-search/review/seal-boundary
D=artifacts/kv-cache-reuse/li-k-search/seal-boundary
OUT=${1:?supply a fresh output directory}
SNAP=${2:?supply the pinned native snapshot directory}
PHYSICAL=${3:-}
SUBJECT_RUN=${4:-}
PY=${PYTHON_FOR_REVIEW:-../native-capture-venv/bin/python}
case "$PY" in
    /*) ;;
    */*) PY="$PWD/$PY" ;;
    *) PY=$(command -v "$PY") ;;
esac
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
SNAP=$(realpath "$SNAP")
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
sha256sum --quiet -c "$R/inputs.sha256"
sha256sum --quiet -c "$R/SHA256SUMS"
"$PY" -B "$R/evidence.py" --output "$OUT/inputs.sha256"
cmp "$R/inputs.sha256" "$OUT/inputs.sha256"
"$PY" -B "$R/wrapper_regression.py" --output "$OUT/wrapper-regression.json"
cmp "$R/wrapper-regression.json" "$OUT/wrapper-regression.json"
"$PY" -B "$R/native_replay.py" "$SNAP" --output "$OUT/native.json" > "$OUT/native.log"
cmp "$R/native.json" "$OUT/native.json"
if [ -z "$SUBJECT_RUN" ]; then
    SUBJECT_RUN="$OUT/subject"
    SNAPSHOT="$SNAP" PY="$PY" sh "$D/reproduce.sh" "$SUBJECT_RUN" > "$OUT/subject-wrapper.log" 2>&1
else
    SUBJECT_RUN=$(realpath "$SUBJECT_RUN")
fi
"$PY" -B "$R/entry_replay.py" "$SUBJECT_RUN" --output "$OUT/entry-replay.json" --compare "$R/entry-replay.json"
PHYSICAL=$(realpath "${PHYSICAL:-$SUBJECT_RUN/results}")
run_layer() {
    layer=$1
    tag=$(printf '%02d' "$layer")
    "$PY" -B "$R/archive_replay.py" "$layer" --output "$OUT/archive-$tag.json"
    "$PY" -B "$R/whole_frames.py" "$layer" "$PHYSICAL" --output "$OUT/whole-$tag.json"
    "$PY" -B "$R/cap_reissue.py" "$layer" --output "$OUT/cap-$tag.json"
    "$PY" -B "$R/reissue.py" "$layer" --output "$OUT/decisions-$tag.json"
    "$PY" -B "$R/quadratic_ports.py" "$layer" --output "$OUT/quadratic-$tag.json"
    "$PY" -B "$R/full_ports.py" "$layer" "$PHYSICAL" --output "$OUT/full-$tag.json"
    for name in archive whole cap decisions quadratic full; do
        cmp "$R/$name-$tag.json" "$OUT/$name-$tag.json"
    done
}
workers=''
for layer in 0 13 27; do
    run_layer "$layer" > "$OUT/layer-$layer.log" 2>&1 &
    workers="$workers $!"
done
status=0
for worker in $workers; do
    wait "$worker" || status=1
done
[ "$status" -eq 0 ]
"$PY" -B "$R/lifecycle_review.py" --files "$OUT" --output "$OUT/lifecycle.json"
cmp "$R/lifecycle.json" "$OUT/lifecycle.json"
"$PY" -B "$R/consolidate.py" --files "$OUT" --output "$OUT/receipt.json"
cmp "$R/receipt.json" "$OUT/receipt.json"
