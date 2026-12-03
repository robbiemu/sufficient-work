#!/usr/bin/env bash
set -euo pipefail
umask 077

if [[ $# -lt 3 || $# -gt 4 ]]; then
    printf 'Usage: %s cpu|cuda REFERENCE_DIRECTORY RUN_DIRECTORY [both|p1]\n' "$0" >&2
    exit 2
fi

phase="$1"
reference="$2"
run="$3"
scope=${4:-both}
case "$scope" in
    both) cap=480s ;;
    p1) cap=330s ;;
    *) exit 2 ;;
esac

source_dir=$(cd -- "$(dirname -- "$0")" && pwd)
c2a_base=$(dirname -- "$source_dir")
python=${C2A_PYTHON:-/opt/userenv/.venv/bin/python}
export PYTHONPATH="$PWD/scripts:$c2a_base:$c2a_base/feature-comparison"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

run_step() {
    local name="$1" limit="$2" status=0
    shift 2
    timeout --foreground --signal=TERM --kill-after=5s "$limit" \
        "$python" -B -u -X faulthandler "$@" > "$run/$name.json" 2> "$run/$name.stderr" || status=$?
    printf '%s\n' "$status" > "$run/$name.exit"
    return "$status"
}

if [[ "$phase" == cpu ]]; then
    checkpoint="$PWD/gpu-sprint/t2d/assets/checkpoint/model.safetensors"
    mkdir -- "$run"
    run_step cpu-gate 180s "$source_dir/sweep.py" cpu --reference "$reference" --run "$run" \
        --checkpoint "$checkpoint"
    (cd -- "$run" && sha256sum cpu-gate.json > cpu-gate.sha256)
    exit
fi

if [[ "$phase" == cuda ]]; then
    exec timeout --signal=TERM --kill-after=7s "$cap" \
        bash "$source_dir/run.sh" capped-device "$reference" "$run" "$scope"
fi
[[ "$phase" == capped-device ]]

test "$(cat "$run/cpu-gate.exit")" = 0
(cd -- "$run" && sha256sum -c cpu-gate.sha256)
test "$(nvidia-smi --query-gpu=name --format=csv,noheader)" = NVIDIA\ A100-SXM4-80GB
mkdir -- "$run/cuda-attempt"
nvidia-smi --query-gpu=index,uuid,name,driver_version,memory.total --format=csv,noheader > "$run/device.txt"
run_step probe 40s "$c2a_base/feature-comparison/compare.py" probe

jobs=(p1-256-feature p1-256-sample p1-128-sample p1-128-feature)
if [[ "$scope" == both ]]; then
    jobs+=(p0-256-sample p0-256-feature p0-128-feature p0-128-sample)
fi
for job in "${jobs[@]}"; do
    IFS=- read -r panel outputs arm <<< "$job"
    limit=65s
    if [[ "$panel" == p0 ]]; then
        limit=40s
    fi
    sleep 2
    nvidia-smi --query-gpu=pstate,temperature.gpu,clocks.sm,clocks.mem --format=csv,noheader > "$run/$job.before.txt"
    run_step "$job" "$limit" "$source_dir/sweep.py" cuda --reference "$reference" --run "$run" \
        --panel "$panel" --outputs "$outputs" --first "$arm"
done
