#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 5 ]]; then
  printf '%s\n' 'Usage: reproduce.sh /absolute/checkpoint /absolute/greedy-bf16 /absolute/seventh-bf16 /absolute/middle-bf16 /absolute/python' >&2
  exit 2
fi
checkpoint=$1
greedy=$2
seventh=$3
middle=$4
python_bin=$5
repo=$PWD
packet=$repo/artifacts/kv-cache-reuse
layer0=$packet/layer0
discovery=$repo/artifacts/kv-key-discovery
work=$(rtk proxy mktemp -d)
revision=b8cfa9896a969b7dba3adb365ce7827de0de1aee
rtk proxy git archive "$revision" scripts \
  artifacts/kv-summary-sprint/replay_li_levels.py \
  artifacts/kv_decoder_exact_exponents_16k.json \
  artifacts/rekv-engineering/panel/pins/manifest.json \
  artifacts/rekv-engineering/panel/pins/middle-manifest.json \
  | rtk proxy tar -x -C "$work"
rtk proxy mkdir -p "$work/greedy" "$work/seventh" "$work/middle"
pin=$work/artifacts/rekv-engineering/panel/pins/manifest.json
middle_pin=$work/artifacts/rekv-engineering/panel/pins/middle-manifest.json
imports="$layer0:$packet:$work/scripts:$work/artifacts/kv-summary-sprint:$discovery:$repo/artifacts/kv-bridge:$repo/artifacts/kv-lazy-tree"
if [[ -n "${PYTHONPATH:-}" ]]; then
  imports="$imports:$PYTHONPATH"
fi
replay() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    PYTHONPATH="$imports" sh -c 'cd "$1" && shift && exec "$@"' replay \
    "$work" "$python_bin" -B "$@"
}

replay "$layer0/generate.py" "$packet/greedy-manifest.json" "$greedy" "$checkpoint" "$work/greedy"
replay "$layer0/generate.py" "$pin" "$seventh" "$checkpoint" "$work/seventh" --teacher-forced
replay "$layer0/generate.py" "$middle_pin" "$middle" "$checkpoint" "$work/middle" --teacher-forced
replay "$layer0/joint_v2.py" "$packet/greedy-manifest.json" "$greedy" "$work/greedy" "$work/greedy-v2" \
  --formats "$packet/greedy-formats.json.gz" --comparators "$packet/greedy-baselines.json.gz"
replay "$layer0/joint_v2.py" "$pin" "$seventh" "$work/seventh" "$work/seventh-v2" \
  --formats "$discovery/formats.json.gz"
replay "$layer0/joint_v2.py" "$middle_pin" "$middle" "$work/middle" "$work/middle-v2"
replay "$layer0/summary.py" "$work/joint-summary.json" \
  --panel greedy "$work/greedy-v2/joint-results.json" "$packet/greedy-manifest.json" \
  --panel seventh "$work/seventh-v2/joint-results.json" "$pin" \
  --panel middle "$work/middle-v2/joint-results.json" "$middle_pin"
replay "$layer0/replay_exact.py" "$packet/greedy-manifest.json" "$greedy" "$work/greedy" \
  "$work/greedy-v2" "$work/greedy-audit.json" --formats "$packet/greedy-formats.json.gz"
replay "$layer0/replay_exact.py" "$pin" "$seventh" "$work/seventh" \
  "$work/seventh-v2" "$work/seventh-audit.json" --formats "$discovery/formats.json.gz"
replay "$layer0/replay_exact.py" "$middle_pin" "$middle" "$work/middle" \
  "$work/middle-v2" "$work/middle-audit.json"
replay "$layer0/check_receipts.py" "$layer0" "$work"
replay "$layer0/review_fixture.py" "$work/review-fixture.json"
rtk proxy cmp "$layer0/review-fixture.json" "$work/review-fixture.json"
printf '%s\n' "$work"
