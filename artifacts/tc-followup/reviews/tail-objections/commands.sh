#!/bin/bash
set -euo pipefail

review=artifacts/tc-followup/reviews/tail-objections
upstream=artifacts/tc-followup/reviews/orientation-tail
probes=artifacts/tc-followup/probes

shasum -a 256 --status -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 --status -c SHA256SUMS)

replay() {
    python3.11 -B "$1.py" | cmp - "$1.txt"
}

replay "$probes/sharp"
replay "$upstream/check"
replay "$upstream/panels"
replay "$review/check"
replay "$review/iid"
printf '%s\n' 'Both manifests and all five transcripts matched.'
