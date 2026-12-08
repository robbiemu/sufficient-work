# Progressive row bounds with lossless key backing

The native reader pays for the physical three-bit prefix, opens a one-bit refinement plane only on reached row groups, and buys exact BF16 ranks from the surviving rows. The paid walk meets the published first-entry, heavy, sample-union and adaptive-stop transcript on the two SmolLM3 PG-19 64K layer-17 group-0 endpoints. [Endpoint replay](progressive_rows.py) · [Receipts](progressive-rows.json) · [Prior bucket screen](../native-buckets/README.md)

| Key-side bytes | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Three-bit prefix with raw backing | 4,497,664 | 4,357,888 |
| Progressive prefix with rank backing | 3,993,088 | 3,837,440 |
| Physical signed selective comparator | 4,611,840 | 4,534,272 |
| Progressive saving against signed | 618,752 | 696,832 |

The three-bit prefix stores a 512 B pair of BF16 extrema and 48 B of row codes per 128-row seal. The extra bit bisects each code's interval. One aligned 128 B line serves eight rows; the traversal reaches 2,041 and 1,521 of those lines. Closed directed intervals include cutpoints and finite-BF16 edges. The BF16 rank suffix uses the three-bit interval and allows exact signed words, including signed zeros. Rows are byte aligned. Each seal's rank payload is padded to a 128 B boundary. A reader gets row offsets by adding the previously purchased code widths from that seal and a paid page offset. The endpoint rank reads cost 329,856 and 221,056 B. The pivot purchases 6 and 17 exact witnesses followed by 1,457 and 1,046 total exact pool rows including those witnesses.

## Matched publication and warm queries

The address replay preserves the exact earned stops and the original mark tape on all 384 queries of the development trajectory. An independent directed replay of the terminal addresses recovers the paid endpoint masks and all fine and rank line hashes. The three-bit route without the extra bit saved 84,748,544 B over these calls with a higher marginal p95 than signed. The progressive route saved 254,755,584 B and lowered the marginal p95 from 4,706,502.4 to 4,128,038.4 B. Its smallest per-query margin was 412,160 B. [Three-bit cadence](cadence.jsonl) · [Progressive cadence](progressive-cadence.jsonl)

Sealed progressive backing grows from 13,211,520 to 13,288,704 B. The corresponding signed extents grow from 10,774,400 to 10,837,760 B. The writer ledger prices new immutable key data, the initial directory, and changed directory lines at all three seals. Common raw tail appends and original-value charges cancel. With publication fused into key arrival, modeled net key savings are 252,305,024 B across all 384 calls and 11,823,872 B on the 22 offsets used in the PR #16 panel. With an extra candidate-only standalone input reread, the 22-offset saving becomes a 4,920,192 B increase. [Writer and schedule replay](lifetime.py) · [Matched ledger](lifetime.json)

## In-range transfer

The format and scheduled cases were fixed before applying this reader to the transfer archives. The progressive method won against signed on 169 of 336 group calls and against the merged exact-key rolling reader on 294. Aggregate joint query traffic was 4.27% above signed and 54.98% below rolling. The two comparisons use the same original operands. The selective signed and progressive arms use the same sampled values; rolling scans exact keys and uses its original directed value policy.

| Transfer slice | Wins vs signed | Aggregate joint saving vs signed |
| --- | ---: | ---: |
| SmolLM3 RULER 64K, 36 layers | 40 / 72 | −1.32% |
| SmolLM3 RULER 32K, layer 17 | 22 / 22 | 13.34% |
| Qwen2.5 PG-19 and RULER 32K, layer 13 | 44 / 44 | 8.18% |
| Qwen3 PG-19 and RULER 32K, layer 13 | 1 / 44 | −14.74% |

On SmolLM3 RULER 64K, 19 layers won at both endpoints. Across the frozen transfer cells, the largest observed error after casting the sampled result to FP32 was 1.533% of original weighted value RMS. This is a dense comparison on fixed captures. A directed emitted-word gate and closed-loop trajectories are separate. [Frozen plan](transfer-freeze.json) · [Transfer program](transfer.py) · [Cell receipts](transfer/)

## Limits and follow-up

These traffic ledgers count unique persistent lines with in-call retention. The CPU reference can decode a retained three-bit page several times. Its workspace ledger enumerates several payloads and arrays, while a deployed reader must price actual retention, reaccess and spills. The replay scans 52 B per sealed row before optional refinement, so query work remains linear in context length. Its exact-candidate transcript establishes zero missed sample mass at the tested stops. Ordinary unopened mass has a separate upper bound; the paid bound is still loose. The experimental adaptive entry point covers successful sparse stops, and the transfer model explicitly prices dense completion. [Li §7](https://arxiv.org/html/2610.24991v1#S7) · [K3 settlement criterion](../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md#what-would-settle-it)

The next byte test splits the mandatory three-bit read into a cheaper initial prefix and addressed refinement lines. The three-bit code remains the lossless rank reference. A shorter initial pass must also fund row-offset recovery and preserve the adaptive pivot and sample transcript. This directly tests the floor that dominates the losing transfer layers.

## Reproduce

Use Python 3.12.10, NumPy 2.5.5 and the [authenticated archives](../../rolling-generalization/capture/README.md#stage-a-verified-recapture). Set PACKET to this directory, ARCHIVE to the 64K SmolLM3 PG-19 layer-17 archive, RAW to the staged raw root, and OUT to a scratch directory. Run from the repository root with one BLAS thread.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/row_reader.py" "$ARCHIVE" "$OUT/paid_rows.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/cadence.py" "$ARCHIVE" "$OUT/paid_rows.json" "$OUT/cadence.jsonl"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/progressive_rows.py" "$PACKET/row_reader.py" "$ARCHIVE" "$OUT/progressive-rows.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/progressive_cadence.py" "$PACKET/row_reader.py" "$ARCHIVE" "$OUT/cadence.jsonl" "$OUT/progressive-rows.json" "$OUT/progressive-cadence.jsonl"
rtk proxy "$PYTHON" -B "$PACKET/lifetime.py" "$ARCHIVE" "$OUT/progressive-rows.json" "$OUT/progressive-cadence.jsonl" "$OUT/lifetime.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/transfer.py" "$PACKET/transfer-freeze.json" "$RAW" "$PACKET/row_reader.py" "$PACKET/cadence.py" "$OUT/transfer" --jobs 3
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/audit.py" "$ARCHIVE"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/wire_boundary.py" "$ARCHIVE"
rtk proxy "$PYTHON" -B "$PACKET/small_cases.py"
~~~
