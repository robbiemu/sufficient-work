#!/bin/bash
# Build only the copied sources. Leave the worktree and older packages alone.
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/pr22-loss.XXXXXXXX")
echo "Local build directory retained at $tmp" >&2
cp -R "$here/LossGate" "$here/LossGate.lean" "$here/Audit.lean" "$here/Replay.lean" \
  "$here/GlobalReplay.lean" \
  "$here/lakefile.toml" "$here/lean-toolchain" "$tmp/"
cd "$tmp"
export LEAN_NUM_THREADS=1
lean --version
lake --wfail build LossGate
lake env lean -j1 -DwarningAsError=true Audit.lean
lake env lean -j1 -DwarningAsError=true --run Replay.lean
lake env lean -j1 -DwarningAsError=true --run GlobalReplay.lean "$tmp/global-fixtures.jsonl"
if [[ -f "$here/../decisions.py" ]]; then
  python3 -B "$here/compare_global.py" "$tmp/global-fixtures.jsonl"
else
  echo "The Python comparison requires the repository copy of decisions.py."
fi
