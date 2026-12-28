#!/bin/bash
# Offline verification. Never contacts a worker or downloads a model.
set -euo pipefail
cd "$(dirname "$0")"
py=${PYTHON:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
check_manifest() {
    if command -v sha256sum >/dev/null; then
        sha256sum --quiet --check SHA256SUMS
    else
        shasum -a 256 -c SHA256SUMS > /dev/null
    fi
}
check_manifest
for dir in lean wide/lean thresholds/lean rectangle/lean menu/lean; do
    (cd "$dir" && check_manifest)
done
tmp=$(mktemp -d "${TMPDIR:-/tmp}/pr22-calibration.XXXXXXXX")
echo "Temporary build and accounting outputs in $tmp" >&2
"$py" -B -S -m unittest test_decisions test_stream test_frontier_check test_cost_limits test_accounting test_prefix test_proofs
"$py" -B -S wide/test_accounting_width.py
"$py" -B -S rectangle/test_box.py
"$py" -B -S menu/test_menu.py
"$py" -B -S stage.py "$tmp/job"
plan="$tmp/job/scripts"
"$py" -B -S choose.py receipts "$plan/routes.json"
cmp routes.json "$plan/routes.json"
"$py" -B -S replay.py --plan "$plan"
"$py" -B -S replay_paired.py --plan "$plan"
"$py" -B -S check_signs.py
"$py" -B -S examples.py
"$py" -B -S ledger.py
"$py" -B -S tables.py > "$tmp/RESULTS.md"
cmp RESULTS.md "$tmp/RESULTS.md"
"$py" -B -S reuse.py > "$tmp/reuse.md"
cmp reuse.md "$tmp/reuse.md"
"$py" -B -S wide/report_width.py --plan "$plan" > "$tmp/width.md"
cmp wide/RESULTS.md "$tmp/width.md"
for part in thresholds rectangle; do
    "$py" -B -S "$part/check.py" > "$tmp/$part.txt"
    cmp "$part/checked.txt" "$tmp/$part.txt"
done
"$py" -B -S menu/report_menu.py --plan "$plan" > "$tmp/menu.md"
cmp menu/RESULTS.md "$tmp/menu.md"
if [[ ${1:-} == --receipts-only ]]; then exit 0; fi
for source in products fused; do
    "${CXX:-c++}" -std=c++17 -O3 -fno-math-errno -ffp-contract=off -fPIC -shared \
        -I../tc-followup/calibration "$source.cpp" -o "$tmp/$source.so"
done
"$py" -B test_reference.py
for name in test_products test_service test_study test_cache_scope audit_arithmetic; do
    "$py" -B "$name.py" "$tmp/products.so"
done
"$py" -B test_fused.py "$tmp/fused.so"
"$py" -B test_paired.py "$tmp/products.so" "$tmp/fused.so"
for name in test_norm test_shared test_signs test_width; do
    "$py" -B "wide/$name.py" "$tmp/products.so"
done
"$py" -B menu/test_driver.py "$tmp/products.so"
