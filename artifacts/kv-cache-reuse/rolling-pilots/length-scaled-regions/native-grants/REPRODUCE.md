# Reproduce native exact shared sampling

Use `run.py` for these replays and for experiments with new rank policies. It derives the reviewed row-zero repair into a fresh temporary directory before every command. It runs those scripts with the evidence checkout as the working directory. The original scripts and receipts document the measured policies and their source hashes. [Runner](run.py) · [Repair derivation](repair_origin_accounting.py) · [Frozen experiment report](README.md)

## Check the origin inventory

Set `REPO` to the absolute path of the evidence checkout, `PY` to assertion-enabled Python 3.12.10 with NumPy 2.5.5, and `OUT` to an existing writable directory. Use absolute paths for archive inputs and results when launching from another directory.

The independent regression uses a 1,040-row sealed pool and one exact suffix row. The origin search buys row zero, but all four heads choose the suffix and no proposal revisits row zero. The repaired raw and slack ledgers charge all 1,026 observed K rows. The resulting bill is 267,008 K bytes including metadata and 262,400 V bytes. The check uses synthetic operands. [Independent boundary check and source hashes](../review/grants/repair-recheck.json)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PACK="$REPO/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/native-grants"
RUN="$PACK/run.py"
REVIEW="$PACK/../review/grants"
rtk proxy "$PY" -B "$RUN" "$REPO" check-origin > "$OUT/repair-recheck.json"
rtk proxy cmp "$OUT/repair-recheck.json" "$REVIEW/repair-recheck.json"
rtk proxy "$PY" -B "$RUN" "$REPO" fixture > "$OUT/fixture.json"
rtk proxy cmp "$OUT/fixture.json" "$PACK/fixture.json"
~~~

## Replay the native grants

Set `RAW` to the authenticated SmolLM3 archive root and `CFG` to the staged model config. The two primary native receipts produced by the repaired runner use its derived source hash and agree with the original receipts on all decisions and prices. [Input checksums](inputs.sha256) · [Independent receipt comparison](../review/grants/repaired-receipts-check.json)

~~~sh
rtk proxy "$PY" -B "$RUN" "$REPO" scaled_pick_compare "$RAW" "$CFG" "$OUT/true-scaling64.json" \
    --arms sink:0:16 rank:1024:16 rank:1024:128 --grids mass-real mass-sparse mass-one --group-risk
rtk proxy "$PY" -B "$RUN" "$REPO" scaled_pick_compare "$RAW" "$CFG" "$OUT/true-scaling-ladder.json" \
    --lengths 16384 32768 --arms rank:1024:16 --grids mass-sparse mass-one --group-risk
rtk proxy cmp "$OUT/true-scaling64.json" "$REVIEW/fixed64.json"
rtk proxy cmp "$OUT/true-scaling-ladder.json" "$REVIEW/fixed-ladder.json"
rtk proxy "$PY" -B "$RUN" "$REPO" spotcheck "$RAW" "$CFG" "$OUT/true-scaling64.json" "$OUT/spotcheck.json" \
    --also "$OUT/true-scaling-ladder.json"

rtk proxy "$PY" -B "$RUN" "$REPO" slack "$RAW" "$CFG" "$OUT/width64.json" \
    --arms sink:0:16 sink:0:128 sink:0:512 sink:0:65536 rank:1024:16 rank:1024:128 rank:1024:512 rank:1024:65536 --group-risk
rtk proxy "$PY" -B "$RUN" "$REPO" slack "$RAW" "$CFG" "$OUT/ladder.json" \
    --lengths 16384 32768 --arms sink:0:16 sink:0:128 rank:1024:16 rank:1024:128 --group-risk
rtk proxy "$PY" -B "$RUN" "$REPO" slack "$RAW" "$CFG" "$OUT/grid-controls.json" \
    --arms rank:1024:128 --grids fixed scaled mass-full mass --all-upper --group-risk
rtk proxy "$PY" -B "$RUN" "$REPO" old_rank "$RAW" "$CFG" "$OUT/old-rank64.json" \
    --arms fourier:7768:16 rank:4096:16 --grids mass-one mass-sparse --group-risk
for width in 16 128
do
    rtk proxy "$PY" -B "$RUN" "$REPO" paired_probe "$RAW" "$CFG" "$OUT/width64.json" "$OUT/paired$width.json" --widths "$width"
done
~~~
