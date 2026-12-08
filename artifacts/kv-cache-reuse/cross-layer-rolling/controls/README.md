# Cross-layer screening of certified KV traffic

Evidence revision `daa7366`. Qwen2.5-1.5B-Instruct uses two KV groups of six heads and 128-dimensional BF16 operands. Each quoted invocation includes both groups, with the exact recent suffix, cold construction, BF16 append writes, decode seals, and charged fallbacks. A block is 128 source rows and a line is 128 bytes. P95 ranks paired per-invocation differences as percentages of raw BF16 K+V bytes on that invocation. All captured trajectories use native exact greedy forwards.

## Frozen whole-key regional routing

Twelve original held-out layer-13 histories cover two PG-19 books and two RULER seeds at each of 16K, 24K, and 32K. Each has all 64 consecutive steps. Recapture reproduced all first-generation IDs and layer-13 Q/K/V hashes before writing layers 6, 20, and 27. The previously authored regional reader routes group 1 at 4-bit average synopsis width, one-eighth of nominated tiles, proposal budget .015, zero extra value reserve, 2.5% missed ordinary mass and 5% weighted RMS. Group 0 stays static. One native layer-13 control reproduced every published group-call bill, mask, output and certificate.

| Layer | Warm tiles closed across calls | Joint wins | Lifetime delta in bytes | Pooled paired p95 | Max ordinary missed mass bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 0 | 0 of 768 | +238,578,816 | +1.253 pp | 0 |
| 20 | 10,251 | 305 of 768 | +58,305,664 | +1.548 pp | 1.295% |
| 27 | 1,209 | 3 of 768 | +247,141,504 | +1.715 pp | 1.373% |

Each layer has 751 warm calls. Every emitted output passed the 5% bound. No query required an output retry or ordinary-mass reopening. Each of the six workload–context cells had positive paired p95 at all three layers. Layer 20 reduced total traffic in RULER 16K and 24K. It paid for its synopsis with exact-key savings on 495 warm calls. Layer 27 did so on 14. At layer 20, PG-19 book 6412 at 16K and offset 15 closed three tiles. It saved 69,760 B in exact key reads but paid 145,664 B for synopsis reads and 228,992 B more for selected V, producing a 362,240 B total increase.

`transfer-results/` has the 36 per-history/layer receipts and [the transfer summary](transfer-summary.json.gz) contains their complete summary. `anchor/` contains the control replay.

## Frozen static selective values

The four 32K histories are PG-19 books 30312 and 30752, and RULER seeds 38 and 39. Each of the 28 layers has all 64 captured consecutive steps, with addition of previously absent layers audited by the original layer-13 hashes. The static transfer screen used offsets 0, 1, 7, 15, 23, 31, 39, 47, 55 and 63, and both sides of reached seals. That gives 44 measured invocations per layer and 1,232 in total. All append writes enter the phase totals, including offsets without a measured reader. One independent control identifies the same frozen static and full .045-coded outputs, certificates and traffic as the original source packet. The sparse screen also checked the fast physical-read equivalent against the byte-backed complete reader at 896 group-route endpoints.

The frozen static selective V reader lowered pooled paired p95 at 6 of 28 layers against full .045 V and 4 of 28 against full .049 V. Against the stronger .049 arm, four layers won in both workload cells with cold and seal costs, and eight did so on warm calls. All heads certified. The maximum issued static and .049 complete bounds were 4.898% and 4.9002%. Both arms use the same full exact packed-K cache. Static layer 6 saves 1,569,280 B of V on the warm screen while adding about 50.82 MB of compressed spool traffic and 22.60 MB of other fields and scratch. Layer 13 saves about 193.98 MB of selected V against about 62.31 MB of extra scratch and fields on the same warm screen.

The separate 12-history, all-64-step comparison at layers 6, 20 and 27 against .045-priced full coded values saw pooled paired p95 changes of +9.601, +1.029 and +6.523 pp. Layer 20 saved 925.94 MB in aggregate, despite its p95 loss.

`all-layer-32k-sparse/` and [the sparse summary](all-layer-32k-sparse-summary.json.gz) hold the all-layer comparison. `complete-transfer/` and [the complete transfer summary](complete-transfer-summary.json.gz) hold the three full-consecutive transfers.

## Rolling nested-value development recost

This check uses PG-19 30312 and RULER 38 only. It takes certified row widths from the original .049 complete value builder, writes canonical sign-magnitude high nibbles with a positive sign for integer zero, and makes no per-layer adjustment. It charges the 896 B/tile sidecar, aligned prefix and refinement banks, directory changes and all reached writes. This development recost uses binary64 estimator decisions. A separate directed replay is required for a certificate claim.

Across 616 sampled invocations at 28 layers, the uncompressed recost wins 609 and lowers pooled paired p95 at 27 layers. It saves 574,475,776 B across the 56 history–layer samples. The maximum observed error is 4.054% of dense weighted RMS. A charge-only replay with independently serialized level-1 Deflate reduces complete .049 V bytes by 314,105,856 B. Against this strengthened ordinary format, the uncompressed nested policy saves 260,369,920 B in 48 of 56 history samples and lowers the paired tail at 13 layers.

After applying the same optional Deflate to each nested value bank, holding the development masks fixed, the nested recost saves 820,692,352 B. It wins 615 of 616 calls and lowers paired p95 at each of the 28 sampled layers. Pooled layer-wise p95 changes range from −4.805 to −0.091 pp. The largest remaining boundary is PG-19 book 30312's layer-0 cold call. Each physical record round-trips to its old payload using a charged compressed length and an encoded tag in an existing aligned directory entry. The sidecar stays uncompressed. Compressor CPU work, deployment latency and closed-loop quality are outside this serialized-byte model.

Two disjoint nominal 32K histories at all layers are ready in `new-all-layer-32k/`. PG-19 book 15562 and RULER seed 75 use the first 64 offsets of the original 256-step growing panel. Their native layer-13 prefixes agree with the verified 256-step originals. The original complete 64-step holdout pair PG-19 30752 and RULER 39 can also be held out from formulation.

## Reproduction files

- `capture_qwen.py` captures and pins the native histories while comparing layer-13 operand hashes.
- `replay.py` and `summarize.py` run the frozen .015 regional routing with regenerated exact-packed static.
- `static_vs_complete.py` and `summarize_selective.py` compare frozen selective V with complete .045 and .049 arms.
- `local_error_probe.py` measures development-only headroom for independent coarser value re-encoding and exact spectral/actual-error grants. It does not substitute a directed proof.
- `nested_frontier_recost.py` independently recosts canonical signed-magnitude prefix decisions on the two development histories.
- `deflate_control.py` regenerates optional level-1 Deflate whole records from the .049 packed-V tape and rechecks every payload.
- `nested_deflate_recost.py` physically re-encodes both nested banks and applies the same optional independent codec to all banks. The `--directed` extension of this diagnostic accepts uncompressed directed receipts. Use the dedicated [price audit](audit_directed_prices.py) for the final compressed held-out records.

On the capture host, use the pinned MLX 0.32.5 and Python 3.12.10 environment. Requests for local Metal require the approved local-GPU sandbox exception. CPU replays use NumPy 2.5.5. Set the directory variables to the pinned local inputs and a writable scratch directory for the reader sources. The capture manifests are included under [captures](captures/). Results are files with the case ID in the name.

```sh
repo="$REPO"
work="$CONTROL_WORK"
py="$PYTHON"
metal="$PINNED_MLX"
kv="$repo/artifacts/kv-cache-reuse"
base="$L13_HOLDOUT_BF16"
checkpoint="$CHECKPOINT"
rtk proxy mkdir -p "$work"
rtk proxy cp "$CONTROL_PACKET/"*.py "$work/"

rtk proxy env PYTHONPATH="$metal" "$py" -B "$work/capture_qwen.py" "$repo" \
  "$kv/layer13-holdout/manifest.json" "$base" "$checkpoint" "$work/transfer"
rtk proxy "$py" -B "$work/replay.py" "$repo" "$work/transfer" "$work/transfer-results"
rtk proxy "$py" -B "$work/summarize.py" "$work/transfer-results" "$work/transfer-summary.json"
rtk proxy "$py" -B "$work/static_vs_complete.py" "$repo" "$work/transfer" "$work/complete-transfer" \
  --layer 6 20 27 --eta .045 --full
rtk proxy "$py" -B "$work/summarize_selective.py" "$work/complete-transfer" "$work/complete-transfer-summary.json"

rtk proxy env PYTHONPATH="$metal" "$py" -B "$work/capture_qwen.py" "$repo" \
  "$kv/layer13-holdout/manifest.json" "$base" "$checkpoint" "$work/all-layer-32k" \
  --case pg19-test-30312-32768 --case pg19-test-30752-32768 \
  --case ruler-niah_multikey_1-seed-38-32768 --case ruler-niah_multikey_1-seed-39-32768 \
  --layers {0..27}
rtk proxy "$py" -B "$work/static_vs_complete.py" "$repo" "$work/all-layer-32k" \
  "$work/all-layer-32k-sparse" --eta .045 --eta .049 --physical-controls
rtk proxy "$py" -B "$work/summarize_selective.py" "$work/all-layer-32k-sparse" "$work/all-layer-32k-sparse-summary.json"
rtk proxy "$py" -B "$work/local_error_probe.py" "$repo" "$work/all-layer-32k" \
  "$work/all-layer-32k-sparse" "$work/local-error-development"
rtk proxy "$py" -B "$work/nested_frontier_recost.py" "$repo" "$work/all-layer-32k" \
  "$work/all-layer-32k-sparse" "$work/nested-frontier-development" \
  --case pg19-test-30312-32768 --case ruler-niah_multikey_1-seed-38-32768
rtk proxy "$py" -B "$work/deflate_control.py" "$repo" "$work/all-layer-32k" \
  "$work/nested-frontier-development" "$work/deflate-v-development"
rtk proxy "$py" -B "$work/nested_deflate_recost.py" "$repo" "$work/all-layer-32k" \
  "$work/nested-frontier-development" "$work/both-deflate-v-development"

rtk proxy env PYTHONPATH="$metal" "$py" -B "$work/capture_qwen.py" "$repo" \
  "$kv/growing-layer13/manifest.json" "$L13_GROWING_BF16" \
  "$checkpoint" "$work/new-all-layer-32k" --max-calls 64 \
  --case pg19-test-15562-32768 --case ruler-niah_multikey_1-seed-75-32768 \
  --layers {0..27}
rtk proxy "$py" -B "$work/static_vs_complete.py" "$repo" "$work/new-all-layer-32k" \
  "$work/complete-new-all-layer-32k" --eta .049
```

The matching sparse controls for PG-19 15562 and RULER 75 are in [complete-new-all-layer-32k](complete-new-all-layer-32k/). The full [rolling comparison](../reproduction.md#earlier-selective-comparison) matches these and the two other holdout cases from the original sparse archive.

## Reconstructing the frozen holdout bytes

The byte audit consumes directed results and the corresponding captured operand files. It checks the frozen reader and encoder digests in `audit_directed_prices.py`. It independently packs and decodes the complete .049-coded records, the sign-magnitude prefixes and exact code refinements, and level-1 Deflate records in both modes. It regenerates precise 128-byte charges separately for the key records, two value banks, directories, 896 B certificate records, cold construction, local appends, and decode seals. It uses the directed run's masks to decide which already regenerated refinement records its ledger should charge.

```sh
suite="$PRIMARY_PACKET"
rtk proxy "$py" -B "$work/audit_directed_prices.py" "$repo" \
  "$ROLLING_BF16" "$suite/receipts" "$work/directed-holdout-price-audit" \
  --case pg19-test-15562-32768 --layer 0 --layer 6 --layer 13 --layer 19
rtk proxy "$py" -B "$work/audit_directed_prices.py" "$repo" \
  "$ROLLING_BF16" "$suite/receipts" "$work/directed-holdout-price-audit" \
  --case ruler-niah_multikey_1-seed-39-32768 --layer 0 --layer 1 --layer 2 --layer 3
```

The eight history–layer replays cover 1,024 group calls, with exact agreement on every billed field in both arms. The byte check consumes the directed masks and checks the costs of the choices those masks encode. [Byte-audit receipts](directed-holdout-price-audit/) · [Independent numerical and complete-format checks](../review/README.md)
