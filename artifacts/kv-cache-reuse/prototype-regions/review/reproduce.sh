#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 10 ]]; then
    echo "Usage: bash reproduce.sh REPO REGIONAL_POLICY GREEDY_CAPTURE GREEDY_STORE NEAR32_CAPTURE NEAR32_STORE MIDDLE_CAPTURE MIDDLE_STORE PYTHON OUTPUT" >&2
    exit 2
fi
repo=$1
policy=$2
greedy=$3
greedy_store=$4
near=$5
near_store=$6
middle=$7
middle_store=$8
python_bin=$9
out=${10}
review=$(rtk proxy dirname "$0")
pins=$repo/artifacts/rekv-engineering/panel/pins
kv=$repo/artifacts/kv-cache-reuse
near_mf=$pins/manifest.json
mid_mf=$pins/middle-manifest.json
greedy_mf=$kv/greedy-manifest.json
near_base=$kv/layer0/seventh-joint.json
run() {
    rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python_bin" -B "$@"
}
rtk proxy mkdir -p "$out"
near_ids=(pg19-test-29973-32768 pg19-test-30312-32768 pg19-test-30752-32768
    ruler-niah_multikey_1-seed-37-32768 ruler-niah_multikey_1-seed-38-32768 ruler-niah_multikey_1-seed-39-32768)
mid_ids=(pg19-test-26493-16384 ruler-niah_multikey_1-seed-41-16384
    pg19-test-26493-24576 ruler-niah_multikey_1-seed-41-24576)

run "$policy/mixed.py" "$repo" "$near" "$near_store" "$near_mf" "$near_base" "$out/full-replay.json.gz" --prompt "${near_ids[@]}"
rtk proxy cmp "$out/full-replay.json.gz" "$policy/transfer.json.gz"
run "$policy/mixed.py" "$repo" "$greedy" "$greedy_store" "$greedy_mf" "$kv/layer0/greedy-joint.json" "$out/development.json.gz"
rtk proxy cmp "$out/development.json.gz" "$policy/development.json.gz"
run "$policy/replay.py" "$repo" "$greedy" "$greedy_store" "$out/oracle-two.json.gz" --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-40-16384 --offset 0 63
run "$review/receipt_audit.py" "$repo" "$near" "$near_store" "$near_mf" "$near_base" "$policy/transfer.json.gz" "$out/audit.json"
run "$review/dense_witness.py" "$repo" "$policy" "$near" "$near_store" "$near_mf" "$policy/transfer.json.gz" "$out/dense.json"
check_sparse() {
    local captures=$1 stores=$2 manifest=$3 label=$4
    shift 4
    run "$policy/sparse_values.py" "$repo" "$captures" "$stores" "$manifest" "$out/$label.json.gz" "$@"
    rtk proxy cmp "$out/$label.json.gz" "$policy/$label.json.gz"
    run "$review/selective_audit.py" "$repo" "$captures" "$stores" "$manifest" "$policy/$label.json.gz" "$out/audit-$label.json"
}
check_sparse "$greedy" "$greedy_store" "$greedy_mf" sparse-values
check_sparse "$near" "$near_store" "$near_mf" sparse-transfer --prompt "${near_ids[@]}"
check_sparse "$middle" "$middle_store" "$mid_mf" sparse-fresh --prompt "${mid_ids[@]}"
for name in audit.json dense.json audit-sparse-values.json audit-sparse-transfer.json audit-sparse-fresh.json; do
    rtk proxy cmp "$out/$name" "$review/$name"
done
