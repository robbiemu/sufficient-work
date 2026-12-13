#!/bin/sh
# Check a completed reader-only run of seal-boundary/reproduce.sh from the repo root.
# The model-forward receipt is a pinned input. No new model capture is claimed.
set -eu
subject=${1:?supply the output directory of the reader-only run}
out=${2:?supply a new directory for the independent replay}
R=artifacts/kv-cache-reuse/li-k-search/review/seal-boundary
D=artifacts/kv-cache-reuse/li-k-search/seal-boundary
py=${PYTHON_FOR_REVIEW:-python3}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir "$out"
sha256sum --quiet -c "$R/inputs.sha256"
sha256sum --quiet -c "$R/SHA256SUMS"
"$py" -B "$R/evidence.py" --output "$out/inputs.sha256"
cmp "$out/inputs.sha256" "$R/inputs.sha256"
for name in calls.csv lifecycle.csv cumulative.csv resources.csv summary.json boundaries.json build-ledgers.json overlap.json
do
    cmp "$subject/$name" "$D/$name"
done

# Rebuild every independent layer receipt. Use the fresh physical frames.
check_layer() {
    layer=$1
    tag=$(printf '%02d' "$layer")
    "$py" -B "$R/archive_replay.py" "$layer" --output "$out/archive-$tag.json"
    "$py" -B "$R/whole_frames.py" "$layer" "$subject/results" --output "$out/whole-$tag.json"
    "$py" -B "$R/cap_reissue.py" "$layer" --output "$out/cap-$tag.json"
    "$py" -B "$R/reissue.py" "$layer" --output "$out/decisions-$tag.json"
    "$py" -B "$R/quadratic_ports.py" "$layer" --output "$out/quadratic-$tag.json"
    "$py" -B "$R/full_ports.py" "$layer" "$subject/results" --output "$out/full-$tag.json"
    for name in archive whole cap decisions quadratic full
    do
        cmp "$out/$name-$tag.json" "$R/$name-$tag.json"
    done
    echo "Matched all six reader and frame receipts on layer $layer"
}
workers=''
for layer in 0 13 27
do
    check_layer "$layer" > "$out/layer-$layer.log" 2>&1 &
    workers="$workers $!"
done
status=0
for pid in $workers
do
    wait "$pid" || status=1
done
if [ "$status" != 0 ]
then
    echo "A receipt failed. See the layer logs in $out." >&2
    exit 1
fi

# lifecycle_review reads this historical receipt for the old-prefix overlap.
cp "$R/native.json" "$out/native.json"
"$py" -B "$R/lifecycle_review.py" --files "$out" --output "$out/lifecycle.json"
cmp "$out/lifecycle.json" "$R/lifecycle.json"
echo "Matched 18 layer receipts and the lifetime ledger using the archived forward receipt."
