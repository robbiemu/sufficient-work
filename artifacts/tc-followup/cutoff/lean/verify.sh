#!/bin/bash
# Build away from both the worktree and the historical Lean package.
set -euo pipefail
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/tc-angle.XXXXXXXX")
echo "Local build directory retained at $tmp" >&2
cp -R "$here/AngleGate" "$here/AngleGate.lean" "$here/Audit.lean" "$here/Replay.lean" \
  "$here/lakefile.toml" "$here/lean-toolchain" "$tmp/"
cd "$tmp"
export LEAN_NUM_THREADS=1
lean --version
lake --wfail build AngleGate
lake env lean -j1 -DwarningAsError=true Audit.lean
python3.11 -B "$here/cases.py" emit | lake env lean -j1 -DwarningAsError=true --run Replay.lean > reply.txt
python3.11 -B "$here/cases.py" compare < reply.txt
