#!/bin/sh
set -eu
R=artifacts/kv-cache-reuse/li-k-search/review/append-fine
PY=${PYTHON_FOR_REVIEW:-../native-capture-venv/bin/python}
OUT=${1:?Pass an output directory from the repository root}
mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c "$R/inputs.sha256"
sha256sum --quiet -c "$R/SHA256SUMS"
(cd "$R" && sha256sum --quiet -c design.sha256)
"$PY" -B "$R/evidence.py" --output "$OUT/inputs.sha256"
cmp "$OUT/inputs.sha256" "$R/inputs.sha256"
"$PY" -B "$R/boundaries.py" --output "$OUT/boundaries.json"
cmp "$OUT/boundaries.json" "$R/boundaries.json"
for layer in 0 13 27
do
    tag=$(printf '%02d' "$layer")
    "$PY" -B "$R/ports_check.py" "$layer" --output-dir "$OUT"
    "$PY" -B "$R/controls.py" "$layer" --output "$OUT/controls-$tag.json"
    "$PY" -B "$R/full_issuer.py" "$layer" --output "$OUT/full-issuer-$tag.json"
    "$PY" -B "$R/allocations.py" "$layer" --output "$OUT/allocations-$tag.json"
    for file in "streams-$tag.json" "ports-$tag.json" "controls-$tag.json" "full-issuer-$tag.json"
    do
        cmp "$OUT/$file" "$R/$file"
    done
done
"$PY" -B "$R/charges.py" --receipts "$OUT" --output "$OUT/accounting.json"
cmp "$OUT/accounting.json" "$R/accounting.json"
"$PY" -B "$R/compare.py" --receipts "$OUT" --output "$OUT/receipt.json"
