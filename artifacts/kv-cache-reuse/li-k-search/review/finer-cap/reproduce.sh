#!/bin/sh
set -eu
R=artifacts/kv-cache-reuse/li-k-search/review/finer-cap
D=artifacts/kv-cache-reuse/li-k-search/finer-cap
PY=${PYTHON_FOR_REVIEW:-../native-capture-venv/bin/python}
OUT=${1:?Pass a fresh output directory from the repository root}
mkdir -p "$OUT/review" "$OUT/subject" "$OUT/tables"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

sha256sum --quiet -c "$R/inputs.sha256"
sha256sum --quiet -c "$R/SHA256SUMS"
"$PY" -B "$R/evidence_review.py" --inputs "$OUT/review/inputs.sha256"
cmp "$R/inputs.sha256" "$OUT/review/inputs.sha256"
"$PY" -B "$R/boundaries.py" --output "$OUT/review/boundaries.json"
cmp "$R/boundaries.json" "$OUT/review/boundaries.json"
"$PY" -B "$D/fixtures.py" --output "$OUT/subject/fixtures.json"
for layer in 0 13 27
do
    tag=$(printf '%02d' "$layer")
    "$PY" -B "$R/decision_review.py" "$layer" --output "$OUT/review/native-$tag.json"
    cmp "$R/native-$tag.json" "$OUT/review/native-$tag.json"
    "$PY" -B "$D/run_native.py" --layer "$layer" --output "$OUT/subject"
    "$PY" -B "$D/check8.py" --layer "$layer" --receipts "$OUT/subject" --output "$OUT/subject/author-check-$tag.json"
done
"$PY" -B "$D/account8.py" --receipts "$OUT/subject" --output "$OUT/tables"
"$PY" -B "$R/account_review.py" --receipts "$OUT/review" --output "$OUT/review/accounting.json"
cmp "$R/accounting.json" "$OUT/review/accounting.json"
"$PY" -B "$R/evidence_review.py" --results "$OUT/subject" --tables "$OUT/tables" --output "$OUT/review/implementation.json"
"$PY" -B "$R/evidence_review.py" --receipts "$OUT/review" --output "$OUT/review/receipt.json"
cmp "$R/receipt.json" "$OUT/review/receipt.json"
