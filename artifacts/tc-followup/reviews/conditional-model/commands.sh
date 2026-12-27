#!/bin/bash
set -euo pipefail
x=artifacts/tc-followup
r="$x/reviews/conditional-model"
q="$x/query-orientations"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
bash "$x/probes/structure/commands.sh"
shasum -a 256 -c "$q/inputs.sha256"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | cmp - "$q/prices.csv"
python3.11 -B "$q/report.py" | cmp - "$q/counts.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/panels.py" | cmp - "$r/panels.txt"
