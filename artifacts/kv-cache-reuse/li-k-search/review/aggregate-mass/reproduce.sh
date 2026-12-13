#!/bin/sh
# All comparison filenames below are relative to the directory holding this script.
set -eu
repo=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
review="$repo/artifacts/kv-cache-reuse/li-k-search/review/aggregate-mass"
(cd "$repo" && sha256sum -c --quiet "$review/inputs.sha256")
(cd "$review" && sha256sum -c --quiet SHA256SUMS)
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$review"
for name in alice code; do
    case "$name" in
        alice)
            capture=../../native-screen/capture
            receipts=../../aggregate-mass
            manifest=a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686
            ;;
        code)
            capture=../../aggregate-native/capture
            receipts=../../aggregate-native/results
            manifest=41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0
            ;;
    esac
    for layer in 0 13 27; do
        tag=$(printf '%02d' "$layer")
        file="$name-$tag.json"
        python -B panel_check.py --capture "$capture" --receipts "$receipts" --manifest "$manifest" --layer "$layer" --output "$out/$file"
        cmp "$file" "$out/$file"
    done
    file="$name-writer.json"
    python -B economics.py --panel "$name" --capture "$capture" --receipts "$receipts" --output "$out/$file"
    cmp "$file" "$out/$file"
done
python -B baseline_audit.py --output-dir "$out"
for name in alice code; do cmp "$name-historical.json" "$out/$name-historical.json"; done
python -B isolated.py > "$out/isolation.json"
python -B boundaries.py > "$out/boundaries.json"
python -B summarize_review.py > "$out/comparisons.json"
for file in isolation boundaries comparisons; do cmp "$file.json" "$out/$file.json"; done
# Traced allocation peaks depend on process history and allocator version.
python -B writer_workspace.py --output-dir "$out"
