#!/usr/bin/env bash
# Run from artifacts/tc-overnight with Python 3.11, NumPy and CPU PyTorch available.
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd)
shasum -a 256 --quiet -c "$R/INPUTS.sha256"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/t:$PWD/checks${PYTHONPATH:+:$PYTHONPATH}"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3.11 -B t/test_current.py | sed '/^repeat_query /d' | diff -u t/test_current.txt -
python3.11 -B t/test_exact.py | diff -u t/test_exact.txt -
python3.11 -B t/test_layers.py | diff -u t/test_layers.txt -
python3.11 -B t/test_four.py | sed -e '/^repeat_query /d' -e '/^private_tape /d' | diff -u t/test_four.txt -
echo "All input pins and four supplied test summaries match."
python3.11 -B "$R/witness.py"
python3.11 -B "$R/check.py"
