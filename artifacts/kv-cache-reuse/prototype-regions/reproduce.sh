#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 10 ]]; then
    rtk proxy printf '%s\n' 'usage: bash reproduce.sh REPO PYTHON GREEDY_BF16 GREEDY_JOINT SEVENTH_BF16 SEVENTH_JOINT SEVENTH_MANIFEST MIDDLE_BF16 MIDDLE_JOINT OUT' >&2
    exit 2
fi
packet=${BASH_SOURCE[0]%/*}
repo=$1
python=$2
greedy=$3
greedy_store=$4
seventh=$5
seventh_store=$6
seventh_manifest=$7
middle=$8
middle_store=$9
out=${10}
rtk proxy mkdir -p "$out"
base="$repo/artifacts/kv-cache-reuse"
greedy_manifest="$base/greedy-manifest.json"
middle_manifest="$repo/artifacts/rekv-engineering/panel/pins/middle-manifest.json"
transfer=(pg19-test-29973-32768 pg19-test-30312-32768 pg19-test-30752-32768
          ruler-niah_multikey_1-seed-37-32768 ruler-niah_multikey_1-seed-38-32768 ruler-niah_multikey_1-seed-39-32768)
fresh=(pg19-test-26493-16384 pg19-test-26493-24576 ruler-niah_multikey_1-seed-41-16384 ruler-niah_multikey_1-seed-41-24576)
py() {
    rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$python" -B "$@"
}
py "$packet/replay.py" "$repo" "$greedy" "$greedy_store" "$out/oracle.json.gz"
mixed_dev=("$packet/mixed.py" "$repo" "$greedy" "$greedy_store" "$greedy_manifest" "$base/layer0/greedy-joint.json")
py "${mixed_dev[@]}" "$out/development.json.gz" --pair-span 128 --pair-groups 1
py "${mixed_dev[@]}" "$out/wide-dev.json.gz" --pair-span 65535 --pair-groups 0 1
py "${mixed_dev[@]}" "$out/middle-dev.json.gz" --pair-span 2048 --pair-groups 0 1 --offset 0 31 63
py "$packet/mixed.py" "$repo" "$seventh" "$seventh_store" "$seventh_manifest" "$base/layer0/seventh-joint.json" \
    "$out/transfer.json.gz" --pair-span 128 --pair-groups 1 --prompt "${transfer[@]}"
sparse_dev=("$packet/sparse_values.py" "$repo" "$greedy" "$greedy_store" "$greedy_manifest")
py "${sparse_dev[@]}" "$out/sparse-values.json.gz"
for budget in .005 .015 .03 .045; do
    py "${sparse_dev[@]}" "$out/frontier$budget.json.gz" --key-tolerance "$budget" --iterative \
        --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-36-32768 --offset 0 31 63
done
py "$packet/sparse_values.py" "$repo" "$seventh" "$seventh_store" "$seventh_manifest" "$out/sparse-transfer.json.gz" --prompt "${transfer[@]}"
py "$packet/sparse_values.py" "$repo" "$middle" "$middle_store" "$middle_manifest" "$out/sparse-fresh.json.gz" --prompt "${fresh[@]}"
py "$packet/summarize.py" "$out/oracle.json.gz" "$out/development.json.gz" "$out/transfer.json.gz" "$out/summary.json"
py "$packet/sparse_summary.py" "$out"
py "$packet/check.py" "$repo" "$seventh" "$seventh_store" "$seventh_manifest" "$out/transfer.json.gz" "$out/wire-and-scratch.json"
for p in oracle development transfer wide-dev middle-dev sparse-values sparse-transfer sparse-fresh frontier.005 frontier.015 frontier.03 frontier.045; do
    rtk proxy cmp "$packet/$p.json.gz" "$out/$p.json.gz"
done
rtk proxy cmp "$packet/summary.json" "$out/summary.json"
rtk proxy cmp "$packet/sparse-summary.json" "$out/sparse-summary.json"
py - "$packet/wire-and-scratch.json" "$out/wire-and-scratch.json" <<'PY'
import json
import sys
from pathlib import Path

def stable(path):
    data=json.loads(Path(path).read_bytes())
    for history in data["histories"]:
        for group in history["groups"]:
            assert group.pop("python_numpy_query_peak_bytes")>0
    return data

assert stable(sys.argv[1]) == stable(sys.argv[2])
print("All numerical, physical-format, decision and modelled-byte checks reproduced.")
PY

