# Independent review of growing layer-13 regional reads

K3 asks for a per-head bound on the ordinary mass of disjoint unopened regions, a complete-key fallback and a charged p95 comparison. The streaming reader satisfies those checks on the 24 captured histories in this review. It certifies both groups through all reached offsets. It uses a linear number of index and key records. The transfer ledger favors the regional reader on lifetime joint bytes and the packed static reader on paired p95 in every workload–context cell. The two panels cover one decoder and layer with fixed native queries. The rank and scratch comparisons use serialized 128-byte line costs.

The source checkout is `cd2a99f71a3226c7a119c3f5137653f484e9cf67`. The reference runner and reader SHA-256 values are `63b6894dddd010f32c41b2ce35322844321d2949ef3c0fb012c3da20e701d249` and `4387c753990a9e2474724449971760947782767c2ac99f4ed5bd4e517dd2a231`. The streaming runner and reader are `c3aa03eba9ab9757cdd983a0279ee3137faa6895fb517467436620655025c6c3` and `3519282ecec3d6987b76f71c652dc9a2217ed66ee172ce2391448014d3776428`. Python 3.12.10 and NumPy 2.5.5 were used throughout.

## What the checks established

An independent implementation rebuilt the packed key record lengths directly from the original BF16 words for every history and group. It constructed the first-page exponent dictionary, packed the high bitplanes and exponent exceptions, recompressed the prefix, and priced each raw or compressed record and its directory. The closed-page bitsets reproduced every warm key saving. The script also checked all 24 native file and array digests, published static receipt hashes and source hashes, group-0 equality, append and synopsis publication, all 22,722 warm regional head endpoint pairs, and exact rational nearest-rank statistics. One source and one transfer history were replayed from native operands at every offset with live static decisions. All 640 reference per-group paid receipts matched. The stream’s full 64-offset transfer history matched all 128 of its paid receipts. [Arithmetic checks](arithmetic.json) · [Representative native replays](native-checks.json)

Let \(C\) and \(O\) be the true common-shift weight sums on the closed records and their open complement, including the suffix. The residual norms in each paid proxy bound the row score error by Cauchy–Schwarz, both in the original and power-of-two-scaled coordinates. Outward exponentiation and positive sums give \(C\le U\) and \(O\ge L\). The monotonicity of \(C/(C+O)\) gives \(U/(U+L)\) as an upper bound. The ledger stores an upward enclosure of that ratio. On transfer RULER seed 41 at offset 25, an independent 60-decimal directed computation used exact integer BF16 dot products on all 23,877 rows and all six routed heads. Every shifted closed sum was below its exported upper endpoint and every shifted open sum above its exported lower endpoint. The largest true closed fraction on the call was 0.0353884%, with a 0.383896% bound on that head. [Directed enclosure](precision.json)

For one closed page with returned vector \(x\), coded center \(c\), true coded mean \(\mu\), true mass \(m\) and nominal mass \(M\), the discrepancy after emitting \(M(c-x)\) is the sum of the centered-weight residual, \(m(\mu-c)\) and \((m-M)(c-x)\). Orthogonal projection onto mean-zero weights bounds the first norm by the weight distance to any constant times the page spectral upper bound. The published mean error and mass interval cover the other two terms. On an open page the signed code residual, unread correction norm and weight interval enter the same returned-vector check. Dividing by a lower enclosure of the denominator times the coded RMS and applying the 2% row-relative coding bound yields the stated original-BF16 weighted-RMS certificate. The proposal priority only selects which candidate bounds to evaluate in the final certificate. The largest issued weighted-RMS bounds over both groups were 4.897963% on source and 4.897354% on transfer.

The first sealed tile and cold query determine the bit allocation. Cold and seal ranks use only current keys already available to an exact scan. Later warm calls visit the previous reached call’s rank order and publish their successor ranks from exact-open and proxy-closed nominal masses. All receipt statistics below use consecutive reached offsets. Exploratory sparse-offset runs apply the ordering from the previous sampled call. At cold and seal the reader charges the published rank array and shares the existing static key pass. Computing, normalizing and sorting those ranks presumes local working storage. The code supplies dense sums from already visited keys on those calls.

The original reader only observed the ordinary-mass threshold on these panels. The streaming reader enforces it before value selection. With the configured 2.5% gate, the constant-value fixture with a tentative ordinary upper of 0.9999999999899057 reopened its sole 8,448-byte exact record, certified zero unopened mass and returned the identical vector. On native PG-19 book 5962, testing a threshold of zero forced 16 exact reopens at each of offsets 1 and 2. Each call matched the full exact-key byte bill, including the directory and suffix, and returned zero unopened mass. A separate range fixture has a positive original RMS, all-one queries and values, 128 all-128 prefix keys, and 64 zero suffix keys. Its true returned coordinate is one. In the frozen stream revision the tail-based shift produces an unrepresentable exponential endpoint and the regional calculation raises `ValueError`. A claim over arbitrary finite BF16 inputs would require an exception dispatch. [Forced native completion](native-checks.json) · [Configured-threshold witness](stream-guard/mass-guard.json) · [Representation boundary](range/range.json)

## Charged traffic

| Panel and reader | Joint lifetime saving against static | Pooled paired p95 change | Key-side p95 / BF16 K | Packed static p95 / BF16 K |
| --- | ---: | ---: | ---: | ---: |
| Source, original regional | 413,761,152 B | +0.20779 pp | 71.74677% | 71.17414% |
| Source, streaming | 711,281,792 B | −0.09067 pp | 71.01476% | 71.17414% |
| Transfer, original regional | 62,390,144 B | +0.63584 pp | 72.13098% | 71.13684% |
| Transfer, streaming | 135,623,680 B | +0.24603 pp | 71.34193% | 71.13684% |

Across all 3,787 routed warm calls, the stream and reference receipts agreed on the reported next rank, exact closures, selected-value mask, cutoff and emitted binary64 vector. All exact-key, synopsis, selected-value and compressed-spool lengths agreed. The stream physically constructs and opens individual key and residual records. It charges a fused one-write/one-read interpretation of the 48-byte-per-page nominal-mass tape. The NumPy implementation uses that tape in separate reductions for the total, weighted centers, arithmetic bound and next ordering. The data lines and model describe a prospective serialized implementation. No CPU memory counter or device timing supplied these totals.

Adding one further aligned 48-byte-per-page traversal to every routed warm call costs 27,841,792 B on source and 6,854,656 B on transfer. All 12 history sums on each panel still beat static. Source joint savings become 683,440,000 B and transfer savings become 128,769,024 B. Source 24K PG-19 and RULER paired p95s move from −0.74595 and −0.55246 pp to −0.70952 and −0.51560 pp. Transfer’s corresponding changes move from +0.33185 and +0.02830 pp to +0.36850 and +0.03875 pp. Transfer’s warm-only 24K changes then reach +0.23359 pp and −0.27464 pp, respectively. Under that sensitivity, removing the entire cold and seal delta still gives +0.23359 pp and exactly zero in those two cells. [Stream comparisons and sensitivity](stream-sensitivity.json)

## Reproduction

Use the same packet structure as the producer’s replay instructions, with the four full regional output directories and matching static receipts. Set `REPO`, `PACKET`, `GROWING_BF16`, `TRANSFER_BF16`, `REVIEW`, `OUT`, and `PYTHON` to the checkout, producer packet, native capture roots, review scripts, empty scratch output root and Python interpreter. Use the [producer receipt commands](../README.md#replay) to unpack the ledgers into `RECEIPTS`. Copy the producer source and case ledgers together so the tools can verify their source hashes. Run from the checkout root. The full tools use a single process each and re-create every physical key prefix from its original words.

```sh
rtk proxy cp -R "$PACKET/mass-extension" "$PACKET/stream-extension" "$RECEIPTS/"
rtk proxy "$PYTHON" -B "$REVIEW/independent.py" "$REPO" "$RECEIPTS" "$GROWING_BF16" "$TRANSFER_BF16" "$OUT/arithmetic.json"
rtk proxy "$PYTHON" -B "$REVIEW/stream_sensitivity.py" "$RECEIPTS" "$OUT/stream-sensitivity.json"
case41=ruler-niah_multikey_1-seed-41-24576
rtk proxy "$PYTHON" -B "$REVIEW/precision.py" "$RECEIPTS/mass-transfer/$case41.json" "$TRANSFER_BF16/$case41/layer_13.npz" 25 "$OUT/precision.json"
rtk proxy "$PYTHON" -B "$REVIEW/range_case.py" "$REPO" "$PACKET" "$OUT/range"
rtk proxy "$PYTHON" -B "$PACKET/stream-extension/witness_guard.py" "$REPO" "$OUT/stream-guard"
```

For the representative native and forced-gate comparisons, run these commands with the same static archives used to produce the full receipts. The archive digest includes timing metadata. Regenerating a transfer static archive and the regional receipts together preserves source matching.

```sh
common=(--jobs 1 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010)
transfer=(--manifest "$REPO/artifacts/kv-cache-reuse/layer13-holdout/manifest.json" --baseline-dir "$PACKET/transfer-static")
rtk proxy "$PYTHON" -B "$PACKET/mass-extension/region_screen.py" "$REPO" "$GROWING_BF16" "$OUT/native-src" "${common[@]}" --case pg19-test-10146-16384 --all-offsets
rtk proxy "$PYTHON" -B "$PACKET/mass-extension/region_screen.py" "$REPO" "$TRANSFER_BF16" "$OUT/native-transfer" "${common[@]}" "${transfer[@]}" --case "$case41" --all-offsets
rtk proxy "$PYTHON" -B "$PACKET/stream-extension/region_screen.py" "$REPO" "$TRANSFER_BF16" "$OUT/native-stream" "${common[@]}" "${transfer[@]}" --case "$case41" --all-offsets --verify-reference
rtk proxy "$PYTHON" -B "$PACKET/stream-extension/region_screen.py" "$REPO" "$TRANSFER_BF16" "$OUT/real-guard" "${common[@]}" "${transfer[@]}" --case pg19-test-5962-16384 --offsets 0 1 2 --mass-limit 0
rtk proxy "$PYTHON" -B "$REVIEW/native_checks.py" "$RECEIPTS" "$OUT" "$OUT/native-checks.json"
```
