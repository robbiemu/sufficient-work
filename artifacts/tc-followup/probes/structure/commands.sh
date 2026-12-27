#!/bin/bash
set -euo pipefail
packet=artifacts/tc-followup/probes/structure
shasum -a 256 -c "$packet/inputs.sha256"
python3.11 -B "$packet/check.py" | cmp - "$packet/check.txt"
(cd "$packet" && shasum -a 256 -c SHA256SUMS)
