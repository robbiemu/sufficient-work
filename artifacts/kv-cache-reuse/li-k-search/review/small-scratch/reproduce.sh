#!/bin/sh
set -eu
repo=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
review="$repo/artifacts/kv-cache-reuse/li-k-search/review/small-scratch"
(cd "$repo" && sha256sum -c --quiet "$review/inputs.sha256" && sha256sum -c --quiet "$review/SHA256SUMS")
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$review"
for panel in alice cpython; do
    for layer in 0 13 27; do
        tag=$(printf '%02d' "$layer")
        file="$panel-$tag.json"
        python -B panel.py --panel "$panel" --layer "$layer" --output "$temp/$file"
        cmp "$file" "$temp/$file"
        file="states-$panel-$tag.json"
        python -B states.py --panel "$panel" --layer "$layer" --output "$temp/$file"
        cmp "$file" "$temp/$file"
    done
done
for check in boundaries ports comparisons receipt; do
    python -B "$check.py" > "$temp/$check.json"
    cmp "$check.json" "$temp/$check.json"
done
# Peak allocation and RSS may vary with allocator, process and host. The repeat checks
# the exact profiled decisions and byte bills while recording fresh peak readings.
for layer in 0 13 27; do
    python -B allocation.py --layer "$layer" --output "$temp/measure-$layer.json"
done
