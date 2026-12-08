#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 11 ]]; then
    rtk proxy printf '%s\n' \
        "usage: bash reproduce.sh REPO PYTHON REGIONAL PLANES DEV_CAPTURES DEV_STORES DEV_MASSES FOURTH_CAPTURES FOURTH_STORES FOURTH_MASSES NEW_OUT" >&2
    exit 2
fi

review="$(rtk proxy dirname "$0")"
repo=$1
python=$2
regional=$3
planes=$4
dev_captures=$5
dev_stores=$6
dev_masses=$7
fourth_captures=$8
fourth_stores=$9
shift 9
fourth_masses=$1
out=$2
rtk proxy mkdir "$out"
dev_manifest="$repo/artifacts/kv-cache-reuse/greedy-manifest.json"
fourth_manifest="$repo/artifacts/rekv-solve/directional/resident/fourth/pins/manifest.json"
repricer="$regional/frozen_reprice_planes.py"

py() {
    rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" -B "$@"
}

py "$review/check_corners.py" "$repo" "$regional" > "$out/corners.txt"
py "$repricer" "$repo" "$dev_manifest" "$dev_captures" "$dev_stores" \
    "$planes/development.json.gz" "$dev_masses" "$out/planes-dev-replay.json.gz"
py "$repricer" "$repo" "$fourth_manifest" "$fourth_captures" "$fourth_stores" \
    "$planes/fourth.json.gz" "$fourth_masses" "$out/planes-fourth-replay.json.gz"
py "$regional/check_ledger_metadata.py" "$out/planes-dev-replay.json.gz" \
    "$regional/planes-centered-development.json.gz"
py "$regional/check_ledger_metadata.py" "$out/planes-fourth-replay.json.gz" \
    "$regional/planes-centered-transfer.json.gz"
py "$regional/compare.py" "$regional/development.json.gz" "$out/planes-dev-replay.json.gz" "$out/compare-dev.json"
py "$regional/compare.py" "$regional/transfer.json.gz" "$out/planes-fourth-replay.json.gz" "$out/compare-fourth.json"
py "$review/check_ledgers.py" "$repo" \
    "$regional/development.json.gz" "$out/planes-dev-replay.json.gz" \
    "$planes/development.json.gz" "$out/compare-dev.json" \
    "$dev_captures" "$dev_stores" "$dev_masses" "$dev_manifest" --repricer "$repricer" > "$out/ledger-dev.txt"
py "$review/check_ledgers.py" "$repo" \
    "$regional/transfer.json.gz" "$out/planes-fourth-replay.json.gz" \
    "$planes/fourth.json.gz" "$out/compare-fourth.json" \
    "$fourth_captures" "$fourth_stores" "$fourth_masses" "$fourth_manifest" \
    --stores-pin "$regional/fourth-stores.json" --repricer "$repricer" > "$out/ledger-fourth.txt"

py "$regional/replay_joint.py" "$repo" "$dev_captures" "$dev_stores" "$dev_manifest" \
    "$out/dev-replay.json.gz" --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-36-32768 \
    --batch 24 --adapt-batch --key-weight .8 --initial-allowance .08
py "$regional/replay_joint.py" "$repo" "$fourth_captures" "$fourth_stores" "$fourth_manifest" \
    "$out/fourth-replay.json.gz" --prompt pg19-test-10146-32768 ruler-niah_multikey_1-seed-24-32768 \
    --batch 24 --adapt-batch --key-weight .8 --initial-allowance .08
py - "$regional" "$out" <<'PY'
import gzip
import json
from pathlib import Path
import sys

original, rerun = map(Path, sys.argv[1:])
for a, b in (("development.json.gz", "dev-replay.json.gz"), ("transfer.json.gz", "fourth-replay.json.gz")):
    before = json.loads(gzip.decompress((original / a).read_bytes()))
    after = json.loads(gzip.decompress((rerun / b).read_bytes()))
    selected = {h["id"] for h in after["histories"]}
    before["histories"] = [h for h in before["histories"] if h["id"] in selected]
    assert before == after
PY
