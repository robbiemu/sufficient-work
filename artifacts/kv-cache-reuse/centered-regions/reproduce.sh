#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 8 ]]; then
    rtk proxy printf '%s\n' 'usage: bash reproduce.sh REPO PYTHON DEV_CAPTURES DEV_STORES FOURTH_CAPTURES FIFTH_CAPTURES CHECKPOINT OUT' >&2
    exit 2
fi
packet=${BASH_SOURCE[0]%/*}
planes="$packet/../key-planes"
repo=$1
python=$2
dev=$3
dev_stores=$4
fourth=$5
fifth=$6
checkpoint=$7
out=$8
kv="$repo/artifacts/kv-cache-reuse"
resident="$repo/artifacts/rekv-solve/directional/resident"
dev_pin="$kv/greedy-manifest.json"
fourth_pin="$resident/fourth/pins/manifest.json"
fifth_pin="$resident/fifth/pins/manifest.json"

py() {
    rtk proxy env "PYTHONPATH=$repo/scripts${PYTHONPATH:+:$PYTHONPATH}" \
        OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$python" -B "$@"
}

prepare() {
    local panel=$1 pin=$2 capture=$3
    rtk proxy mkdir -p "$out/$panel-projections"
    py "$kv/layer0/generate.py" "$pin" "$capture" "$checkpoint" "$out/$panel-projections" --teacher-forced
    py "$packet/prepare_stores.py" "$repo" "$pin" "$capture" "$out/$panel-projections" \
        "$out/$panel-stores" "$out/$panel-stores.json"
    rtk proxy cmp "$packet/$panel-stores.json" "$out/$panel-stores.json"
}

prepare fourth "$fourth_pin" "$fourth"
prepare fifth "$fifth_pin" "$fifth"

py "$packet/replay_joint.py" "$repo" "$dev" "$dev_stores" "$dev_pin" \
    "$out/development.json.gz" --key-weight .8 --adapt-batch
py "$packet/replay_joint.py" "$repo" "$fourth" "$out/fourth-stores" "$fourth_pin" \
    "$out/transfer.json.gz" --key-weight .8 --adapt-batch
py "$packet/summarize.py" "$out/development.json.gz" "$out/development-summary.json" \
    --legacy "$kv/prototype-regions/sparse-values.json.gz"
py "$packet/summarize.py" "$out/transfer.json.gz" "$out/transfer-summary.json"

py "$planes/key_planes.py" "$repo" "$dev" "$dev_stores" "$out/development-planes.json.gz" \
    --layout 2:0 2:16 3:24 4:24 4:32 --control-layout 1:0 3:0 4:0 --budgets .0025 .005 .01 \
    --mass-out "$out/development-masses" \
    --export-method drop2-keep0-budget0.005 drop4-keep24-budget0.005 drop4-keep32-budget0.005
py "$planes/fourth.py" "$repo" "$fourth" "$out/fourth-stores" "$out/fourth-stores.json" \
    "$out/fourth-planes.json.gz" --mass-out "$out/fourth-masses"
py "$planes/fifth.py" "$repo" "$fifth" "$out/fifth-stores" "$out/fifth-stores.json" \
    "$out/fifth-planes.json.gz" "$out/fifth-masses"

for panel in development fourth fifth; do
    rtk proxy cmp "$planes/$panel.json.gz" "$out/$panel-planes.json.gz"
done
py "$packet/reprice_planes.py" "$repo" "$dev_pin" "$dev" "$dev_stores" \
    "$out/development-planes.json.gz" "$out/development-masses" "$out/planes-centered-development.json.gz"
py "$packet/reprice_planes.py" "$repo" "$fourth_pin" "$fourth" "$out/fourth-stores" \
    "$out/fourth-planes.json.gz" "$out/fourth-masses" "$out/planes-centered-transfer.json.gz"
py "$packet/reprice_planes.py" "$repo" "$fifth_pin" "$fifth" "$out/fifth-stores" \
    "$out/fifth-planes.json.gz" "$out/fifth-masses" "$out/planes-centered-fifth.json.gz"
for panel in development transfer; do
    py "$packet/compare.py" "$out/$panel.json.gz" "$out/planes-centered-$panel.json.gz" "$out/compare-$panel.json"
done
py "$packet/summarize_composed.py" "$out/planes-centered-transfer.json.gz" "$out/fourth-planes.json.gz" \
    "$out/composed-fourth-summary.json"
py "$packet/summarize_composed.py" "$out/planes-centered-fifth.json.gz" "$out/fifth-planes.json.gz" \
    "$out/composed-fifth-summary.json"

for name in development.json.gz transfer.json.gz development-summary.json transfer-summary.json \
    compare-development.json compare-transfer.json composed-fourth-summary.json composed-fifth-summary.json \
    planes-centered-development.json.gz planes-centered-transfer.json.gz planes-centered-fifth.json.gz; do
    rtk proxy cmp "$packet/$name" "$out/$name"
done
