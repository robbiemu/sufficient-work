set -eo pipefail
x=artifacts/tc-followup
r="$x/reviews/entry-price"
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
for d in "$x/entry-direction" "$x/entry-local" "$x/entry-lower-first" "$x/entry-lower"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
done
python3.11 -B "$r/controls.py" | cmp - "$r/controls.txt"
python3.11 -B "$x/entry-local/summary.py" | cmp - "$x/entry-local/counts.txt"
python3.11 -B "$x/entry-local/refine.py" | cmp - "$x/entry-local/prices.csv"
for d in "$x/entry-lower-first" "$x/entry-lower"
do
  python3.11 -B "$d/summary.py" | cmp - "$d/counts.txt"
  python3.11 -B "$d/check.py" | cmp - "$d/prices.csv"
done
python3.11 -B "$r/audit.py" | cmp - "$r/audit.txt"
