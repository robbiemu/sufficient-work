set -e -o pipefail
x=artifacts/tc-followup
d="$x/entry-direction"
r="$x/reviews/entry-certificate"
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d-first" && shasum -a 256 -c SHA256SUMS)
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$r/boundaries.py" | cmp - "$r/boundaries.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
