# Replay the all-layer comparison

The frozen plan lists the cases, 28 layers, 64 consecutive calls and the policy and source digests. The per-history manifests pin Q, K and V separately at each layer. Every native BF16 trajectory matches the decode IDs and layer-13 operands of its original anchor. PG-19 15562 and RULER 75 use the first 64 calls of the earlier 256-call generation. PG-19 30752 and RULER 39 use their original 64 calls. [Frozen plan](freeze.json) · [Capture and seal boundaries](captures/fronts.json) · [Native capture commands](controls/README.md#reproduction-files)

Use Python 3.12.10 and NumPy 2.5.5. Set REPO to the checkout, PACKET to this directory, ROLLING_BF16 to the directory containing the four pinned native capture folders, and OUT to a writable scratch directory. The capture commands create two all-layer directories. Put the folders for PG-19 30752 and RULER 39 from all-layer-32k and PG-19 15562 and RULER 75 from new-all-layer-32k under ROLLING_BF16. Symlinks to the four folders also work. Each must include its original manifest.json and 28 layer_XX.npz files.

~~~sh
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/rolling_replay.py" "$REPO" "$ROLLING_BF16" "$OUT/receipts" --full --jobs 6
rtk proxy "$PYTHON" -B "$PACKET/rolling_summary.py" "$OUT/receipts" "$OUT/summary.json"
rtk proxy cmp "$OUT/summary.json" "$PACKET/summary.json"
~~~

For context sensitivity, point the same frozen reader at the whole-key transfer captures. This check uses three layers and sparse offsets, including both sides of reached seals. [Transfer capture commands](controls/README.md#reproduction-files)

~~~sh
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/rolling_replay.py" "$REPO" "$TRANSFER_BF16" "$OUT/context" --jobs 3 \
  --layers 6 20 27 --offsets 0 7 31 63 \
  --case pg19-test-6412-16384 --case ruler-niah_multikey_1-seed-14-16384 \
  --case pg19-test-26493-24576 --case ruler-niah_multikey_1-seed-41-24576
rtk proxy "$PYTHON" -B "$PACKET/rolling_summary.py" "$OUT/context" "$OUT/context-summary.json"
rtk proxy cmp "$OUT/context-summary.json" "$PACKET/context-summary.json"
~~~

## Compact layout and persistent space

On successful one-pass receipts with the padded layout, the compact reprice charges the union of aligned 784-byte certificate records. At a seal it rewrites the aligned lines the new records touch and reads the old partial last line where applicable. The remaining ledger and mask are unchanged. The two physical replays below independently execute the compact reader and its seals. Each group row agrees with the corresponding row in the full reprice, including the total, itemized bytes, bound, output digest and mask. [Physical receipts](compact/physical/) · [Independent comparison](review/README.md)

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/compact/compact_recost.py" "$PACKET/receipts" "$OUT/compact-recost"
rtk proxy "$PYTHON" -B "$PACKET/rolling_summary.py" "$OUT/compact-recost" "$OUT/compact-summary.json"
rtk proxy cmp "$OUT/compact-summary.json" "$PACKET/compact/summary.json"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/compact/program/rolling_replay.py" "$REPO" "$ROLLING_BF16" "$OUT/compact-physical" \
  --case pg19-test-30752-32768 --layers 0 4 6 --offsets 0 7 31 63
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/compact/program/rolling_replay.py" "$REPO" "$ROLLING_BF16" "$OUT/compact-physical" \
  --case ruler-niah_multikey_1-seed-39-32768 --layers 6 27 --offsets 0 7 37 38 39 63
rtk proxy "$PYTHON" -B "$PACKET/account_space.py" "$PACKET/review/wire-prices.json.gz" "$OUT/space.json"
rtk proxy cmp "$OUT/space.json" "$PACKET/space.json"
~~~

Regenerate the stronger complete comparison with the independent checker. It reads the capture tensors to rebuild all physical records, checks every paid line and writes the paired ledgers. Its compact pass also takes the physical sample receipts. [Complete comparator and numerical commands](review/README.md#reproduction)

## CPU-only value-wire check

Run the synthetic raw and Deflate round trips with checked-in dependencies and an external scratch directory. Pass any native layer archives after "$OUT".

~~~sh
rtk proxy "$PYTHON" -B - "$REPO" "$PACKET" "$OUT" <<'PY'
import runpy
import sys
from pathlib import Path

repo, packet, scratch = map(Path, sys.argv[1:4])
sys.path.insert(0, str(packet))
from rolling_replay import modules

work = scratch / "wire-dependencies"
work.mkdir(parents=True, exist_ok=True)
modules(repo, work)
checker = packet / "check_split_wire.py"
sys.argv = [str(checker), *sys.argv[4:]]
runpy.run_path(str(checker), run_name="__main__")
PY
~~~

The CPU-only [unavailable-certificate witness](check_unavailable.py) runs the two original gates on the reviewer's 192-row fixture and checks its independent high-precision target.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/check_unavailable.py" "$REPO" "$OUT/wire-dependencies"
~~~

## Earlier selective comparison

The two archived static receipt sets use identical Q/K/V captures to the corresponding rolling receipts. Rebuild each with the static screening reader and match offsets by group and the capture's SHA-256. [Static screen commands](controls/README.md#reproduction-files)

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/compare_previous_static.py" "$PACKET/receipts" "$OUT/rolling-vs-static.json" \
  "$PACKET/controls/all-layer-32k-sparse" "$PACKET/controls/complete-new-all-layer-32k"
rtk proxy cmp "$OUT/rolling-vs-static.json" "$PACKET/rolling-vs-static.json"
~~~

Keep the recorded Python and zlib environment when comparing exact byte counts. The emitted FP64 digests can depend on the local BLAS implementation. Compare the bounds and masks when using a different implementation.
