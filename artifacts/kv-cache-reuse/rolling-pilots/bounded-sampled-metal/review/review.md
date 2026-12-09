# Independent review of the bounded Metal value pilot

The radius pre-screen preserves the reviewed issuer’s acceptance rule. It eliminated every pre-terminal device submission on the two tested development calls. The sampled implementation beat eager issuance in all twelve matched comparisons and lost to fused BF16 attention with a paid deterministic certificate in all twelve. The result establishes a query-stage improvement within this sampled implementation. The measurements stop short of a positive latency result against certified complete reading.

## Evidence and scope

The source checkout was `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the progressive-key and reviewed emitted-word overlay. The fixture is SmolLM3 PG-19 64K, layer 17, group zero, four query heads, positions 65,470 and 65,471 (zero-based) at offsets 382 and 383. The input SHA-256 was independently recomputed as `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. The six existing trials used `deferred-measured.py` (`204577e55ac77cf80b0feec1ff4becad101a26c3fe8338b82da3d390bf65bbc1`). The archived `deferred.py` changes only the order index to support more than six trials. The change has identical behavior for the measured six. [Upstream and measured input pins](../pins.json)

The marks and numerical issuer have the assumptions of the reviewed first-entry analysis. Its per-head chance guarantee uses independent ideal row marks and the stated minimum-mark oracle. The logged BLAKE2b tape is fixed. Four heads sharing a tape do not receive a 5% simultaneous risk guarantee from four individual 5% allocations. This sampled-output verdict addresses the particular code and operands. It supplies neither a deterministic ordinary omitted-mass certificate for K3 nor a closed-loop decoder trajectory.

## Acceptance and emitted words

At the lower denominator endpoint the old gate tests the squared upper endpoint of (R_x+b+g\lVert x-c\rVert) against (D_LQ_L/400). Both output-dependent terms are nonnegative and the addition is rounded upward. Once the stored binary64 endpoints satisfy (b^2>D_LQ_L/400) in exact rational arithmetic, that endpoint fails for every vector that the previous issuer could accept. Equality falls through. For (D_L=Q_L=1), a radius of 0.06 suffices to skip the vector check. A radius of 0.04 and residual of 0.02 can still fail after issuing a proposal. Exactly four materializations is therefore a property of these captures.

The pre-screen lives after the radius, anchor and level arithmetic and before the direct residual of the proposed words. A pending computation captures that head’s paid suffix and sampled inputs and materializes synchronously inside the same call. The guard checks the returned device words. Its accepted branch stores those same words. The initial eager paid version also computed an unneeded host tail numerator, and the paired v2 eager and deferred versions both remove that calculation. At a rejected level the pre-screen avoids the Metal command, the remaining host residual and endpoint checks, and their full diagnostic record. Its timing gain measures the combined change.

I read raw BF16 Q, K and V through a separate memory map, reconstructed the hot, light and suffix coefficients, and implemented the two-word partial and finish reductions in NumPy from their shader operations. The binary64 coefficient values for the hot and suffix rows matched independent score reconstruction exactly on these fixtures. Independent binary64 accumulation, four-head address-union shader ordering, and the actual per-head tail-then-selected shader ordering each agreed with 512/512 expected FP32 words at both calls. The same output hashes occur in every recorded paid sampled arm. The stops and first-entry/heavy/union digests match the checked-in cadence for both offsets. The earlier full per-level seal receipt independently gives 32, 36, 32 and 43 radius exclusions at its four heads, leaving one terminal level at each.

| Offset | Per-head final row counts including suffix | Final sampled FP32 SHA-256 | Max directed sampled ratio | Independently observed maximum |
| --- | --- | --- | ---: | ---: |
| 382 | 816, 432, 369, 705 | `7f87320897e10d0d536db125e1d4e6220c5abb95b2a756a545f1dd3b71be73e1` | 4.564695% | 0.857744% |
| 383 | 296, 130, 103, 231 | `75d5cc4210793272aed7f478fa89ff0c33735304f07cc0c43ee63f2b71329e02` | 4.875595% | 0.693364% |

On the M3 Max I independently ran native MLX 0.32.5 fused grouped attention on the original BF16 inputs. The device returned BF16, which widened exactly to the archived FP32 output hashes `1c64cb71ac38dfce19b223fb6937d9d3ca0c303daa86d8c3cbcae2941091e0c4` and `c9eaf5d8ae8167c8cfffd5eade30f063c2b3f42f40483d1b818b49fb6dedb5ed`. The private review retains those words. I independently enclosed the residual directly as the signed interval sum of (w_i(v_i-x)) in 511-row blocks using the pinned elementary interval primitives. Exact rational endpoint comparisons passed for all eight native heads. The highest independent directed ratios were 0.102309428% warm and 0.135976346% at seal, consistent with the author’s separate numerator/denominator interval accumulation in 256-row blocks. All sixteen empirical dense and sampled ratios agreed with the receipts to numerical precision. [Native output and interval results](native.json)

## Timing

The component’s 24 trials cycle through each of the six orders four times after a complete six-order warm-up. Its timers start with the full coefficient arrays already computed and split and the sparse final union already known. They include copying IDs/weights, encoding commands, synchronization and returned words. The native arm starts with resident Q/K/V, computes both scores and values, widens and returns its result. Raw canonical K/V state, allocation, publication and the certificate lie outside these component timers. Warm and seal component wall medians in microseconds were 255.167/207.2915 for sampled, 546.3335/474.8335 for complete-value, and 389.0005/399.4790 for native. All marginal and paired medians, maxima, minima and nearest-rank p95 values recomputed exactly. Warm sampled p95 was 1,445.792 µs, versus 819.375 and 485.834 µs for the two controls. Seal p95 values were 397.000, 771.041 and 755.625 µs. The paired sampled-minus-native medians were −126.208 and −173.417 µs, with 17/24 and 22/24 wins.

Each v2 phase used all six orders once. All sampled trials independently priced the progressive key reader, line misses, exact pivot and purchased words, marks, frontier, hits, adaptive checks and actual device materializations with the same published state. The complete control ran true fused BF16 attention plus its deterministic host interval check over all raw inputs. The in-timer sampled code also assembles diagnostic paths, digests and level receipts. It clears the Poisson solve cache on each candidate call. The native preparation and immutable resident inputs, fixed table caches, source upload, initial packed construction, shared query decode, writer and raw-value append fall outside the paired reader timer. The first invocation of some host tables can occur inside it. There is no separate candidate warm-up round in this paid experiment.

| Offset | Deferred / trimmed eager / complete medians, ms | Paired deferred minus eager, median and p95, ms | Paired deferred minus complete, median and p95, ms | Deferred wins vs eager / complete |
| --- | --- | --- | --- | --- |
| 382 | 3,621.752 / 3,812.205 / 387.676 | −190.994 / −119.600 | +3,235.700 / +3,301.797 | 6/6 / 0/6 |
| 383 | 1,930.533 / 2,069.422 / 386.438 | −139.745 / −110.777 | +1,544.042 / +1,566.349 | 6/6 / 0/6 |

Nearest-rank p95 with six (or four) samples equals the observed maximum. The four-pair initial eager study separately yielded sampled-minus-complete paired medians +3,562.164 and +1,726.619 ms. Exact raw recalculations and device command totals are in [initial](initial.json) and [deferred](deferred.json).

The earlier repository pilot rebuilt each owner’s cache from cold in 24 matched rounds. Its published timer ran from the real writer operation through the final FP32 acceptance. It measured a packed Deflate complete owner and a rolling value owner with 8 tile slots, 64 synchronized command buffers and a separate host numerator. I recomputed its rolling-minus-complete phase-clock median as +5.747 ms warm and +0.348 ms at seal, with 8 wins out of 24 at each offset. Its requested Metal shared buffers totaled 561,184 B. Its measured paths, inputs at each clock boundary, cache codecs and return arithmetic differ from the current raw-V gather and MLX complete owner, so its wall times only provide historical context.

## Capacity and traffic

The packed-stream LRU limits its dictionary to 32,768 actual 128-byte payloads. It counts line misses on base, fine and rank sources and adds the aligned directory and raw suffix ledger. It has ordinary Python overhead, joined slice temporaries and separate retained decoded metadata, exact keys, value rows, scores, event arrays and clock/frontier records. The 4 MiB bound applies to line payload entries. Measured miss-equivalent K bytes were 4,422,528 warm and 3,837,440 at seal. Corresponding distinct packed/directory/tail K bytes were 4,415,872 and 3,837,440. An additional 128 B norm entry is a logical aligned charge. The directory is materialized from Python offsets.

The fixed sampled-only device allocations reserve 73,728 B for sparse IDs and split weights, 264,192 B for partials, 2,048 B output and 16,760,832 B resident raw V. The allocator reported 18,628,608 B after initialization. Each active group declares 2,112 B threadgroup storage in addition. Dispatches over 2,048 rows fail admission, and this experimental path raises on exhaustion or failed checks. The dense owner had 33,522,688 B incremental MLX input allocations at each offset and returned to its measured zero baseline. The original component’s seal active-memory reading of 67,045,376 B includes the previous still-live phase; v2 explicitly releases the preceding owner. Active bytes at a snapshot describe occupancy at that instant.

Distinct raw sample-plus-tail V payloads were 290,560 and 97,536 B. The deferred four-head sequence actually asks for 594,432 and 194,560 B when summing per-dispatch distinct V. Explicit shared exchanges tally IDs, split weights, both 16-byte shapes and result copies, giving 30,040 and 11,296 B. The field called `physical_V_B` in the component file is unique source extent. Four heads read their operands and memory hardware can cache them. Similarly, `partials_write_read_B` charges one full partial extent each way (154,800 / 55,728 B for deferred). Each return lane also reads its stripe denominator. Counting shader read operands before broadcast/cache gives 128 numerators plus 128 denominator operands per stripe in addition to 129 float2 writes, totaling 231,000 / 83,160 B for the two deferred groups. These counts have no DRAM-counter interpretation. Complete issues one full logical K/V read to the GPU and another to the CPU guard.

The earlier eager incremental tracemalloc peaks were 56,179,497 / 44,531,805 B sampled and 1,359,520 B for each dense guard. Those peaks cover tracked allocations above existing owners and fixed input banks. The eager measurement at the first offset can include one-time lookup-table initialization. Deferred host high-water requires its own profile. The writer reported packed stream/directory extents of 13,263,232 / 13,288,704 B, separately from the raw visible V banks, raw K suffix, Python allocation capacity, and separate copies available to the matching host/device arms. The v2 one-off sampled 128-row seal took 12.181 ms and its two one-row V appends took 9.125/21.5 µs. Native owner construction and chronology were outside the timer, so a whole-append-to-certified-output comparison has no matched observations here.

## Reproduction

Set `PACKET` to the parent packet, `ARCHIVE` to the authenticated development layer-17 NPZ, `PROG` to the `progressive-prefix` packet and `OUT` to a writable scratch directory. Use assertion-enabled `PILOT_PYTHON` with NumPy 2.5.5. The first two scripts check the stored observations with a separate NumPy implementation. The native check uses the pinned interval primitives and Apple Metal, with MLX 0.32.5 installed in the Python environment or on `PYTHONPATH`. Use the checkout root as the working directory.

```sh
review="$PACKET/review"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PILOT_PYTHON" -B "$review/audit.py" "$PACKET" "$ARCHIVE" "$PROG/progressive-cadence.jsonl" "$PACKET/paid.json" "$OUT/initial.json"
rtk proxy cmp "$review/initial.json" "$OUT/initial.json"
rtk proxy "$PILOT_PYTHON" -B "$review/audit_deferred.py" "$PACKET" "$OUT/initial.json" "$OUT/deferred.json"
rtk proxy cmp "$review/deferred.json" "$OUT/deferred.json"
rtk proxy "$PILOT_PYTHON" -B "$review/audit_native.py" "$PACKET" "$ARCHIVE" "$PWD" "$OUT"
rtk proxy cmp "$review/native-382.f32" "$OUT/native-382.f32"
rtk proxy cmp "$review/native-383.f32" "$OUT/native-383.f32"
```

