# Independent check of the carried SmolLM3 history

**The packed reader saved 131,945,600 B over the carried history.** With fused writers it used 2,571,432,832 B against 2,703,378,432 B for packed split, a 4.88% saving. Unfused writers add 33,488,896 B to each arm. The 1,147 calls that issued saved 163,826,560 B. Five dense recoveries cost an extra 11,625,344 B and the writer cost an extra 20,255,616 B.

This checks the carried portion of K4f result `8a9afa2c-bc34-46cf-abf5-6cfddf316d0b` alongside the [six separate histories](split-check.md). I verified the eight receipts against the manifest with SHA-256 `fc6e06a7605cd7a6c9e54c51a0101569af5996bd9b6f94ed5b428e2ff59ae4b6`.

## Checks

[My recalculation](carried-check.py) matched all 12 archived writer prefixes and added the individual transfers. The 388 publications include 125 seals between the first two windows and 253 between the last two. At 16,384 sealed rows the width change reread 780,288 B of old nodes. The short companion stayed resident. The independent packet builder matched all 388 split packet hashes and the rank extents used by the queries. Packing split saved 52,480 B per primary call. After 4,805,632 B of additional publication costs, packing narrowed the reader’s earlier lead by 55,651,328 B.

Across 1,152 primary four-head calls the reader won 1,109 and tied once at 64K offset 45. The 365th ordered prices in each 384-call window gave packed p95 savings of 22,400, 148,224 and 135,552 B at 16K, 32K and 64K. Two 16K redraws saved 39,040 and 59,648 B at p95. Their 768 calls stay outside the lifetime totals. Both sides include the common 128 B norm in lifetime costs and omit it from p95.

All 1,920 rows matched the archived tape and output digests, stops and original prices. Ten CPU calls through the public driver reproduced the selected rows, including the tie and the 32K dense exit. Direct binary64 attention on the original BF16 inputs put all 48 stored checkpoint vectors within 0.826% of original weighted value RMS. These fixed tapes do not validate the fresh-bit failure law. Split receives completed marks and reached thresholds free. The result measures backing transfers on previously studied inputs. An independent full-key policy, ordinary unopened mass and execution time require separate comparisons.

## Recheck

From the repository root, set `A` to this review’s directory, `NEST` and `RAW` to the authenticated capture directories and `SPOT` to scratch output. The first three checks use deposited evidence alone. I used macOS CPython 3.12.10, NumPy 2.5.5 and zlib 1.2.12. The deposited receipt names zlib 1.3.1.

```sh
D=artifacts/kv-cache-reuse/paid-comparisons
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
(cd "$D/evidence" && shasum -a 256 -c SHA256SUMS)
python3 -B "$D/split-audit/native_ledger.py" "$D/evidence" --case nested --redraws
python3 -B "$A/carried-check.py"
python3 -B "$D/split-audit/native_packets.py" "$RAW" --nested "$NEST" --receipts "$D/evidence" --case nested
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --nested "$NEST" --case nested --offsets 45 95 --redraws
python3 -B "$A/carried-check.py" --spots "$SPOT" --nested "$NEST"
```
