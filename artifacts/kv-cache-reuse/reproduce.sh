#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 4 ]]; then
  printf '%s\n' 'Usage: reproduce.sh /absolute/seventh-bf16 /absolute/middle-bf16 /absolute/greedy-bf16 /absolute/python' >&2
  exit 2
fi
seventh=$1
middle=$2
greedy=$3
python_bin=$4
repo=$PWD
packet=$repo/artifacts/kv-cache-reuse
bridge=$repo/artifacts/kv-bridge
discovery=$repo/artifacts/kv-key-discovery
revision=b8cfa9896a969b7dba3adb365ce7827de0de1aee
work=$(rtk proxy mktemp -d)
rtk proxy mkdir -p "$work/layout" "$work/temporal" "$work/projection" "$work/captures"
rtk proxy git archive "$revision" scripts \
  artifacts/kv-summary-sprint/replay_li_levels.py \
  artifacts/kv_decoder_exact_exponents_16k.json \
  artifacts/rekv-engineering/panel/pins/manifest.json \
  artifacts/rekv-engineering/panel/pins/middle-manifest.json \
  | rtk proxy tar -x -C "$work"
rtk proxy ln -s "$seventh" "$work/captures/seventh-bf16"
rtk proxy ln -s "$middle" "$work/captures/middle-bf16"
rtk proxy cp "$packet/layout/layout_screen.py" "$packet/layout/small_prefix.py" "$work/layout/"
rtk proxy cp "$packet/greedy-manifest.json" "$work/greedy-manifest.json"
pin=$work/artifacts/rekv-engineering/panel/pins/manifest.json
middle_pin=$work/artifacts/rekv-engineering/panel/pins/middle-manifest.json
manifest=$work/greedy-manifest.json
greedy_formats=$work/greedy-formats.json.gz
greedy_stops=$work/greedy-stops.json.gz
old_stops=$bridge/stops_first_entry.json.gz
imports="$packet:$packet/layout:$packet/temporal:$packet/projection:$work:$work/scripts:$work/artifacts/kv-summary-sprint:$bridge:$discovery:$repo/artifacts/kv-lazy-tree${PYTHONPATH:+:$PYTHONPATH}"
replay() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    PYTHONPATH="$imports" sh -c 'cd "$1" && shift && exec "$@"' replay \
    "$work" "$python_bin" -B "$@"
}

replay "$packet/greedy_stops.py" "$greedy" "$manifest" "$greedy_stops"
replay "$packet/greedy_formats.py" "$greedy" "$manifest" "$greedy_formats"
replay "$packet/greedy_baselines.py" "$greedy" "$manifest" "$greedy_formats" \
  "$greedy_stops" "$work/greedy-baselines.json.gz" --retained
replay "$packet/projection/coded_value_stream.py" "$greedy" "$manifest" \
  "$work/greedy-baselines.json.gz" "$work/projection/coded-value-stream.json.gz"
replay "$packet/phase_reuse.py" "$greedy" "$manifest" "$work/phase-reuse.json.gz"


replay "$packet/temporal/greedy_temporal.py" "$greedy" "$manifest" "$work/temporal/greedy-temporal.json.gz"
replay "$packet/temporal/greedy_harvest.py" "$greedy" "$manifest" "$greedy_stops" "$work/temporal/greedy-harvest.json.gz"
replay "$packet/temporal/paid_interval_followup.py" "$greedy" "$manifest" \
  "$work/temporal/greedy-harvest.json.gz" "$work/temporal/greedy-paid-interval.json.gz"

for experiment in layout_screen small_prefix actual_caps pivot_paid middle; do
  replay "$packet/replay_layout.py" "$repo" "$work/captures" "$pin" "$middle_pin" "$work/layout" "$experiment"
done
replay "$packet/cap_frontier.py" "$seventh" "$pin" "$work/cap-frontier.json.gz"
replay "$packet/lazy_transport.py" "$seventh" "$pin" "$old_stops" "$work/transport-full.json.gz" --width 8 32 128 --boxes
replay "$packet/lazy_transport.py" "$greedy" "$manifest" "$greedy_stops" "$work/transport-greedy.json.gz" \
  --width 32 128 --orders chronological spatial --offset 0 7 31 63
replay "$packet/live_clock.py" "$greedy" "$manifest" "$work/live-16k.json.gz" --spatial \
  --prompt pg19-test-26239-16384 ruler-niah_multikey_1-seed-40-16384 --layer 0 --offset 63
replay "$packet/live_clock.py" "$greedy" "$manifest" "$work/live-ladder.json.gz" --spatial --layer 13 --offset 63
replay "$packet/block_sampling.py" "$greedy" "$manifest" "$work/new-block-greedy.json.gz" \
  --layer 0 13 27 --width 4 8 --layout chronological spatial --offset 7 63
replay "$packet/ratio_summary.py" "$greedy" "$manifest" "$work/ratio-greedy.json.gz" --offset 7 31 63

replay "$packet/projection/cert_projection.py" "$seventh" "$pin" "$work/projection/static-pinned.json.gz" \
  --formats "$discovery/formats.json.gz" --modes static
replay "$packet/projection/shared_projection.py" "$seventh" "$pin" "$work/projection/shared-pinned.json.gz" \
  --formats "$discovery/formats.json.gz" --features 1
# The archived raw-key greedy arms use this same packed-format receipt
# to add their per-call exact key charges.
replay "$packet/projection/cert_projection.py" "$greedy" "$manifest" "$work/projection/static-greedy.json.gz" --modes static
replay "$packet/projection/shared_projection.py" "$greedy" "$manifest" "$work/projection/shared-greedy.json.gz" --features 1
replay "$packet/projection/stream_shared.py" "$seventh" "$pin" "$work/projection/shared-pinned.json.gz" "$work/projection/stream-all-pinned.json.gz"
replay "$packet/projection/stream_shared.py" "$greedy" "$manifest" "$work/projection/shared-greedy.json.gz" "$work/projection/stream-all-greedy.json.gz"

rtk proxy patch -s -o "$work/hybrid_engine.py" "$packet/projection/cert_projection.py" "$packet/hybrid-options.patch"
replay "$packet/coded_projection.py" "$greedy" "$manifest" "$greedy_formats" "$work/coded-projection-deflate.json.gz" \
  --offset 1 3 7 15 23 31 39 47 55 63 --budget 0.02 --residual-bits 16 --tail-priority --compress-spool
replay "$packet/coded_projection.py" "$greedy" "$manifest" "$greedy_formats" "$work/coded-projection-mixed.json.gz" \
  --offset 1 3 7 15 23 31 39 47 55 63 --budget 0.02 --residual-bits 0
replay - "$packet/coded-projection-mixed.json.gz" "$work/coded-projection-mixed.json.gz" <<'PY'
import gzip
import json
import sys

with gzip.open(sys.argv[1], "rt") as archived, gzip.open(sys.argv[2], "rt") as proof:
    if json.load(archived) != json.load(proof):
        sys.exit("The mixed-width replay differs from its archived receipt.")
PY
replay "$packet/audit_receipts.py" "$work" --replay
printf '%s\n' "$work"
