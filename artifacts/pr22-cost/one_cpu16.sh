#!/usr/bin/env bash
# Use from the root of a private staging directory with a pinned CPU Python on PATH.
set -euo pipefail
umask 077
limit=$1
shift
: "${JOB_STOP_UTC:?provide the hard stop in UTC epoch seconds}"
: "${INPUT:?provide a read-only input tree}"
[[ "$limit" =~ ^[1-9][0-9]*$ && "$JOB_STOP_UTC" =~ ^[1-9][0-9]*$ ]] || exit 75
remaining=$((JOB_STOP_UTC - $(date -u +%s) - 8))
(( remaining > 0 )) || exit 75
if (( limit > remaining )); then limit=$remaining; fi
export CUDA_VISIBLE_DEVICES="" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$PWD/cache" HF_HOME="$PWD/hf" TMPDIR="$PWD"
export PYTHONPATH="$PWD/compat:$PWD/lib:$PWD/scripts"
# PR #22 calibration worker, see memory.md for the authorized amendment.
ulimit -v 16777216
exec 9>"$PWD/worker.lock"
flock -n 9 || exit 75
python -B scripts/night_guard.py
exec nice -n 15 timeout --kill-after=3 "$limit" "$@"
