#!/usr/bin/env bash
set -euo pipefail

review="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bundle="$(cd -- "$review/../.." && pwd)"
output="${1:?Pass a fresh absolute directory for the two root writers and independent audit}"
python="${K_REVIEW_PYTHON:?Set K_REVIEW_PYTHON to the pinned native Python interpreter}"
export K_ROOT_REPO="${K_ROOT_REPO:?Set K_ROOT_REPO to the evidence checkout}"
export K_ROOT_RAW="${K_ROOT_RAW:?Set K_ROOT_RAW to the authenticated capture directory}"
export K_ROOT_CONFIG="${K_ROOT_CONFIG:?Set K_ROOT_CONFIG to the model configuration}"
export K_SMOLLM3_CONFIG="$K_ROOT_CONFIG"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

producer="$output/producer"
control="$bundle/interior-seals"
rtk proxy mkdir -p "$producer"
rtk proxy ln -s "$bundle/aggregate" "$producer/packet"
(
    cd "$producer/packet"
    rtk proxy shasum -a 256 -c SHA256SUMS
)
cd "$K_ROOT_REPO"
for calibration in all ruler; do
    rtk proxy "$python" -B "$producer/packet/run.py" --length 65536 --cal "$calibration" \
        --four-calls --out "$producer/frozen-65536-$calibration"
    rtk proxy "$python" -B "$control/replay.py" "$producer/packet" "$output/replay-$calibration" --cal "$calibration"
done
rtk proxy "$python" -B "$review/check.py" "$producer" "$control" "$output" "$output/review.json"
rtk proxy "$python" -B "$review/kernel.py" "$producer" "$output" "$output/kernel.json"
rtk proxy cmp "$review/review.json" "$output/review.json"
rtk proxy cmp "$review/kernel.json" "$output/kernel.json"
