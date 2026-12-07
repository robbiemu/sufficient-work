#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 4 ]]; then
  printf '%s\n' 'Usage: reproduce.sh /absolute/checkpoint /absolute/middle-tokens /absolute/work /absolute/python' >&2
  exit 2
fi
checkpoint=$1
tokens=$2
work=$3
python_bin=$4
packet=$PWD/artifacts/kv-cache-reuse/generalization
artifacts=$PWD/artifacts
reference=b8cfa9896a969b7dba3adb365ce7827de0de1aee

rtk proxy mkdir -p "$work/reference"
rtk proxy git archive "$reference" scripts/capture_kv_decoder_traces.py scripts/prepare_kv_decoder_prompts.py \
  | rtk proxy tar -x -C "$work/reference"

imports="$work/reference/scripts:$PWD/scripts:$artifacts/kv-cache-reuse/layer0"
imports="$imports:$artifacts/kv-key-discovery:$artifacts/kv-bridge:$artifacts/kv-lazy-tree:$artifacts/kv-summary-sprint"
imports="$imports${PYTHONPATH:+:$PYTHONPATH}"

run() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    PYTHONPATH="$imports" "$python_bin" -B "$@"
}

run "$packet/capture.py" "$checkpoint" "$tokens" \
  "$artifacts/rekv-engineering/panel/pins/middle-manifest.json" "$work/native"
run "$packet/replay.py" "$work/native" "$work/evidence.json.gz" --expected "$packet/evidence.json.gz"
