# Independent check of the six SmolLM3 histories

**The PG-19 64K reversal holds under both writer conventions.** Across six separate histories the packed shared-mark reader used 5,238,918,272 B with fused publication against 5,347,993,216 B for packed split. It saved 109,074,944 B (2.04%), won 1,922 of 2,304 calls and had lower p95 in all six windows. The smallest 16K redraw lead was 1,152 B.

I checked the six-history portion of K4f result `8a9afa2c-bc34-46cf-abf5-6cfddf316d0b` against base `60296a4b2e3fbf7af1644e804a9bc1946d899b94` plus the 18-file snapshot printed by [the receipt check](split-check.py), SHA-256 `84470c0d5208b762e02389a96cbe0d20fae4ea2d80efa058c54fc12f3fcb67ac`. The carried history is outside this review.

## Why p95 and lifetime disagree

PG-19 64K saved 14,848 B at p95. The 383 calls that issued saved 8,987,904 B together. At offset 230 the fourth head exhausted its grid. The reader paid 94,080 B for 751,744 source bits. Split retained 328,320 B of fourth-plane lines and added 8,656,640 B of keys and 16,504,320 B of values. The 36,718,336 B versus 29,080,320 B call erased 7,638,016 B. Queries still saved 1,349,888 B, short of the 4,046,464 B writer premium by **2,696,576 B**.

## What I verified

I independently repriced four arms from the original archives and live receipts, including nine primary dense exits. I checked publication, appends, resident sizes, both writer models, source rounding, all six table rows, the aggregate, all 385 plotted points and the writer line. The 1,536 redraws stayed outside primary totals. Each p95 uses the 365th ordered four-head call of 384, excluding the common 128 B norm that both lifetime bills include. At 26 archived checkpoints, first-hit and first-heavy entry digests, tapes, stored FP32 words and split terms agreed.

The public driver reproduced 15 selected calls including the reversal and the two observations setting the narrowest redraw margin. All selected row fields and packet hashes matched with macOS CPython 3.12.10, NumPy 2.5.5 and zlib 1.2.12. The deposited host reports zlib 1.3.1. A [separate numerical check](split-probe.py) used the issuer’s tapes and grids on five PG-19 calls. Direct binary64 scores reproduced all 66 reached hit and heavy decisions across the full row sets, first entries and trial FP32 words. The maximum observed error against direct dense attention on these five calls was below 0.86% of original weighted value RMS.

Split receives the reached grid and completed tape free. The policy was developed on these inputs. This supports a matched packing comparison and leaves K4f’s independently acting full-key baseline open for SmolLM3. Fixed tapes do not establish the fresh-bit 5% per-call failure bound. Dense recovery is a paid exit. Ordinary unopened mass and timing remain separate.

## Recheck

Run from the repository root with `A` set to this directory. The first command uses only the deposited evidence. The others need authenticated captures under `RAW` and a scratch output directory `SPOT`.

```sh
python3 -B "$A/split-check.py"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --case pg19-65536 --offsets 121 230 247
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --case pg19-16384 --offsets 119 199 262 --redraws
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --case ruler-16384 --offsets 328 --redraws
python3 -B "$A/split-check.py" --spots "$SPOT"
python3 -B "$A/split-probe.py" "$RAW"
```
