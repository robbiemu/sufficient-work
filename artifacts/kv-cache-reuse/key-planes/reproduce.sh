#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 8 ]]; then
  rtk proxy printf '%s\n' 'usage: bash reproduce.sh REPO PYTHON DEV_CAPTURES DEV_STORES FOURTH_CAPTURES FOURTH_STORES FOURTH_STORE_RECEIPT OUT' >&2
  exit 2
fi
packet=${BASH_SOURCE[0]%/*}
repo=$1
python=$2
dev_captures=$3
dev_stores=$4
fourth_captures=$5
fourth_stores=$6
fourth_store_receipt=$7
out=$8
rtk proxy mkdir -p "$out"
run_py() {
  rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$python" -B "$@"
}

run_py "$packet/key_planes.py" "$repo" "$dev_captures" "$dev_stores" "$out/development.json.gz" \
  --layout 2:0 2:16 3:24 4:24 4:32 --control-layout 1:0 3:0 4:0 --budgets .0025 .005 .01
run_py "$packet/summarize.py" "$out/development.json.gz" "$out/development-summary.json"
run_py "$packet/hybrid_development.py" "$out/development.json.gz" "$out/hybrid-development-summary.json"

run_py "$packet/fourth.py" "$repo" "$fourth_captures" "$fourth_stores" "$fourth_store_receipt" "$out/fourth.json.gz"
run_py "$packet/summarize_fourth.py" "$out/fourth.json.gz" "$out/fourth-summary.json"
run_py "$packet/fourth.py" "$repo" "$dev_captures" "$dev_stores" "$fourth_store_receipt" "$out/forced-retry.json.gz" \
  --development-fixture --force-retry --prompt pg19-test-28988-32768 --offset 0
run_py "$packet/summarize_fourth.py" "$out/forced-retry.json.gz" "$out/forced-retry-summary.json"
for name in development.json.gz development-summary.json hybrid-development-summary.json fourth.json.gz fourth-summary.json forced-retry.json.gz forced-retry-summary.json; do
  rtk proxy cmp "$packet/$name" "$out/$name"
done
