#!/bin/bash
# Build only the copied sources. Leave the worktree and older packages alone.
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/pr22-loss.XXXXXXXX")
echo "Local build directory retained at $tmp" >&2
cp -R "$here/LossGate" "$here/LossGate.lean" "$here/Audit.lean" "$here/Replay.lean" \
  "$here/GlobalReplay.lean" "$here/PricedReplay.lean" "$here/RadiusReplay.lean" \
  "$here/lakefile.toml" "$here/lean-toolchain" "$tmp/"
cd "$tmp"
export LEAN_NUM_THREADS=1
lean --version
lake --wfail build LossGate
lake env lean -j1 -DwarningAsError=true Audit.lean
lake env lean -j1 -DwarningAsError=true --run Replay.lean
lake env lean -j1 -DwarningAsError=true --run GlobalReplay.lean "$tmp/global-fixtures.jsonl"
lake env lean -j1 -DwarningAsError=true --run PricedReplay.lean "$tmp/priced-fixtures.jsonl"
lake env lean -j1 -DwarningAsError=true --run RadiusReplay.lean "$tmp/radius-fixtures.jsonl"
if [[ -f "$here/../decisions.py" ]]; then
  python_cmd=${PYTHON:-python3}
  "$python_cmd" -B "$here/compare_global.py" "$tmp/global-fixtures.jsonl"
  "$python_cmd" -B "$here/compare_priced.py" "$tmp/priced-fixtures.jsonl"
  "$python_cmd" -B "$here/compare_radius.py" "$tmp/radius-fixtures.jsonl"
else
  echo "The Python comparison requires the repository copy of decisions.py."
fi
