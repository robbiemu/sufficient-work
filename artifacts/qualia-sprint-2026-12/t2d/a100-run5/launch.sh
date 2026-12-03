#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
if [[ $# == 1 ]]; then
  exec timeout --signal=TERM --kill-after=10s 1490s bash "$0" __bounded "$1"
fi
[[ $# == 2 && "$1" == '__bounded' ]]
mode=$2
RUN=gpu-sprint/t2d/run-5
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false PYTHONUNBUFFERED=1
export PYTHONPATH="$(pwd)/gpu-sprint/t2d/vendor"
export T2D_BATCH_ID="$(date -u +%Y%m%dT%H%M%SZ)-$$"
case "$mode" in
  --cpu-fixture-test)
    OUT="$RUN/fixture/test-run"
    MANIFEST=gpu-sprint/t2d/run-4/fixture/frozen-synthetic.json
    SHA=$(cat gpu-sprint/t2d/run-4/fixture/frozen-synthetic.sha256)
    export T2D_NODE_UUID='CPU-SYNTHETIC-TEST-ONLY'
    DEVICE=cpu
    set -- --test-fixture
    ;;
  --cuda)
    OUT="$RUN/results"
    MANIFEST=gpu-sprint/t2d/run-1/code-frozen.json
    SHA=f76c72d39abbaf1dbbf892aeaa931d626e21792ef4919391a60dedca4557a447
    DEVICE=cuda
    set --
    ;;
  *) exit 2 ;;
esac
mkdir "$OUT"
exec > >(tee "$OUT/batch.log") 2>&1
start=$SECONDS
trap 'rc=$?; trap - EXIT; printf "exit_code=%s elapsed_seconds=%s\n" "$rc" "$((SECONDS-start))" | tee "$OUT/batch-exit.txt"' EXIT
sha256sum --status -c "$RUN/BASELINE-SHA256SUMS"
if [[ "$mode" == '--cuda' ]]; then
  [[ "$(git rev-parse HEAD)" == a11ed6000781f682c49ba25e4d9e5c063c42db6f ]]
  sha256sum --status -c "$RUN/SHA256SUMS"
  grep -qx Q90_CANDIDATE_FIXTURE_PASSED "$RUN/preparation-status.txt"
  T2D_NODE_UUID=$(nvidia-smi --query-gpu=uuid --format=csv,noheader)
  [[ "$T2D_NODE_UUID" =~ ^GPU-[0-9a-f-]+$ ]]
  export T2D_NODE_UUID
  nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader | tee "$OUT/environment.txt"
  python -V | tee -a "$OUT/environment.txt"
fi
printf 'BATCH mode=%s node=%s id=%s\n' "$mode" "$T2D_NODE_UUID" "$T2D_BATCH_ID"
output="$OUT/case-q90"
if python -u -X faulthandler "$RUN/t2d_runner.py" run --manifest "$MANIFEST" --manifest-sha256 "$SHA" --output "$output" --device "$DEVICE" --case q90 --checkpoint-only "$@" --repeats 20 --chunk 256 --fp64-chunk 32 2>&1 | tee "$OUT/q90.log"; then rc=0; else rc=$?; fi
printf '{"case":"q90","exit_code":%d,"batch_id":"%s","node_uuid":"%s"}\n' "$rc" "$T2D_BATCH_ID" "$T2D_NODE_UUID" > "$OUT/q90.status.json"
(( rc == 0 )) || exit "$rc"
sha256sum "$output.offset-0.q-4.q90.timings.json" "$output.offset-0.q-4.q90.flags.npz" "$output.offset-0.q-4.q90.scores.npz" > "$OUT/q90.sha256"
echo 'Q90_PAIRED_CHECKPOINT_WRITTEN'
