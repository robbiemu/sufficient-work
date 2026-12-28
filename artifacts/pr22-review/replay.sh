#!/usr/bin/env bash
# Work only from saved inputs and a temporary copy of the timing driver.
set -euo pipefail
cd "$(dirname "$0")/../.."
here=artifacts/pr22-review
for cohort in fresh depth-lines
do
  shasum -a 256 -c --quiet "artifacts/tc-followup/reviews/$cohort/inputs.sha256"
done
for run in direction/direction_coverage pilot/check calibration/check designs/check one-mask/check
do
  python3 -B "$here/$run.py" | diff -u "$here/$run.txt" -
  echo "Matched $run.txt"
done
python3 -B "$here/selection/check.py"
