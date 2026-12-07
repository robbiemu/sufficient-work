#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 3 ]]; then
  printf '%s\n' 'Usage: reproduce.sh /absolute/seventh-bf16 /absolute/middle-bf16 /absolute/python' >&2
  exit 2
fi
captures=$1
middle_captures=$2
python_bin=$3
repo=$PWD
packet=$repo/artifacts/kv-key-discovery
old=$repo/artifacts/kv-bridge
prior=$repo/artifacts/kv-lazy-tree/seventh-leaf-width.json.gz
rev=b8cfa9896a969b7dba3adb365ce7827de0de1aee
scratch=$(rtk proxy mktemp -d)
rtk proxy git archive "$rev" scripts \
  artifacts/kv-summary-sprint/replay_li_levels.py \
  artifacts/kv_decoder_exact_exponents_16k.json \
  artifacts/rekv-engineering/panel/pins/manifest.json \
  artifacts/rekv-engineering/panel/pins/middle-manifest.json \
  | rtk proxy tar -x -C "$scratch"
rtk proxy cp "$packet"/replay_signed_prefix.py "$packet"/replay_split_prefix.py "$scratch/"
rtk proxy gzip -dc "$old/stops_first_entry.json.gz" > "$scratch/stops.json"

pin="$scratch/artifacts/rekv-engineering/panel/pins/manifest.json"
middle_pin="$scratch/artifacts/rekv-engineering/panel/pins/middle-manifest.json"
imports="$packet:$scratch:$scratch/scripts:$scratch/artifacts/kv-summary-sprint:$old:$repo/artifacts/kv-lazy-tree"
if [[ -n "${PYTHONPATH:-}" ]]; then
  imports="$imports:$PYTHONPATH"
fi
replay() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    PYTHONPATH="$imports" sh -c 'cd "$1" && shift && exec "$@"' bridge \
    "$scratch" "$python_bin" -B "$@"
}

replay "$packet/test_continuation_coverage.py"
replay "$packet/replay_stream_mass.py" "$captures" "$pin" "$scratch/stream.json.gz"
replay "$packet/replay_paired_mass.py" "$captures" "$pin" "$scratch/stops.json" \
  "$old/progressive_first_entry.json.gz" "$scratch/paired.json.gz"
replay "$packet/check_mass_formats.py" "$captures" "$pin" "$scratch/paired.json.gz" "$scratch/formats.json.gz"
replay "$packet/retained_rms.py" "$captures" "$pin" "$scratch/paired.json.gz" "$scratch/retained-rms.json"
replay "$packet/refine_rms.py" "$captures" "$pin" "$scratch/paired.json.gz" \
  "$old/stops_first_entry.json.gz" "$scratch/refined-rms.json.gz"
replay "$packet/summarize_settlement.py" "$scratch/paired.json.gz" "$scratch/formats.json.gz" \
  "$scratch/refined-rms.json.gz" "$scratch/combined-summary.json"
replay "$packet/verify_combined.py" --masks "$scratch/paired.json.gz" \
  --formats "$scratch/formats.json.gz" --refined "$scratch/refined-rms.json.gz" \
  --summary "$scratch/combined-summary.json"
replay "$packet/verify_continuation.py" --captures "$captures" --reader-root "$scratch" \
  --manifest "$pin" --masks "$scratch/paired.json.gz" --retained "$scratch/retained-rms.json" \
  --stops "$scratch/stops.json" --reference "$old/progressive_first_entry.json.gz" \
  --refined "$scratch/refined-rms.json.gz"
replay "$packet/test_mass_boundaries.py"
replay "$packet/check_rms_boundaries.py"

replay "$packet/mass_floor.py" "$captures" "$pin" "$scratch/ordinary-floor-32k.json"
replay "$packet/mass_floor.py" "$middle_captures" "$middle_pin" "$scratch/ordinary-floor-middle.json"

replay "$packet/replay_signed_prefix.py" "$captures" "$pin" "$prior" "$old/stops_first_entry.json.gz" \
  "$old/progressive_first_entry.json.gz" "$scratch/signed-panel.json.gz" \
  --arm row/signed/0-1-2-3-7 row/signed/1-3-7 row/signed/2-3-7 row/signed/0-2-4-7 \
    row/signed/2-7 row/centered/0-1-2-3-7 page/pinned/3-7
replay "$packet/audit_paid_signed.py" "$captures" "$pin" "$prior" "$scratch/stops.json" \
  "$scratch/signed-panel.json.gz" "$scratch/paid-physical-audit.json.gz" --offset 0 63 \
  --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-36-32768
replay "$packet/page_marks.py" "$captures" "$pin" "$prior" "$scratch/stops.json" \
  "$scratch/signed-panel.json.gz" "$scratch/page-marks.json.gz"
replay "$packet/check_signed_codec.py" "$scratch/signed-codec-boundaries.json"
printf '%s\n' "$scratch"
