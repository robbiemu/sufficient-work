#!/bin/bash
set -euo pipefail

review=artifacts/tc-followup/reviews/iid
shasum -a 256 --status -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 --status -c SHA256SUMS)
bash artifacts/tc-followup/reviews/tail-objections/commands.sh
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
printf '%s\n' 'The iid audit manifests and independent transcript matched.'
