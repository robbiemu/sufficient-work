set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
x=artifacts/tc-followup
d="$x/ordered-direction"
r="$x/reviews/direction-cost"
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d-first" && shasum -a 256 -c SHA256SUMS)
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
python3.11 -B "$r/dual.py" | cmp - "$r/dual.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
