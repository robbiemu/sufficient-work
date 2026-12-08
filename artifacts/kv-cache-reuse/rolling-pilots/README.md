# The projection-cap and device timing pilots

These tests follow the two decisions in the [three-model assessment](../rolling-generalization/assessment.md). The evidence is scoped to one in-range SmolLM3-3B PG-19 history at nominal 64K, layer 17, KV group 0. Each call shares its K and V operands across four query heads. The capture is pinned, and both tests reuse published exact controls. [Review response](https://github.com/robbiemu/sufficient-work/pull/16#issuecomment-7497487094) · [Original capture recipe](../rolling-generalization/capture/README.md) · [Pinned operand and byte references](scope.json)

## Native key index

The frozen projection uses only queries from a different 32K book. It fits 31 directions so the projected coordinate minima and maxima and the residual-radius bound fit in one 128-byte node. The exact nonorthogonal identity accounts for the integer-rounded basis. The test checks the first and last queries, with all three intervening seal publications. The comparison uses the same shared row marks and exact signed-key reader. It prices the exact pivot, header purchases, and deduplicated raw key reveals. [Frozen procedure](projection/protocol.md)

### Result

The outward caps and funded pivot reproduce the exact transcript at both endpoints. The address walk uses the attained thresholds and recomputes the stop from paid operands. The funded pivot alone consumes every sealed row on this input. Even when supplied the pivot, the sample traversal still proposes all of those rows.

| Query offset | True pooled hits | Sealed rows proposed | Charged projection, raw K | Projection, signed random reveal | Paid signed scan |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 514 | 65,024 | 17,710,208 B | 11,838,464 B | 4,611,840 B |
| 383 | 317 | 65,408 | 17,814,144 B | 11,907,456 B | 4,534,272 B |

At the last query, the cap exceeds the actual leaf maximum by a median 52.96 logits. The first leaf at the cold query illustrates how a 3.69-logit maximum becomes a 29.15-logit upper bound. This can promote every row in a leaf to a proposal. The basis fits 93.53% of the training query energy. The last holdout query retains about 80–87% of its query norm in the residual across the four heads. The one-line node layout lowers the header bill to 1,045,376 B at the last query. Its granted-pivot strict budget rises from the older layout's 996 to 13,216 additional raw rows. The actual replay proposes 65,091 false rows. Granting true live maxima on the same leaves would give 1,071 total proposed rows on that tape. [Per-query bills and seal publication](projection/projection-receipt.json)

**Decision.** Stop this projection-cap construction at the one-case screen. The paid test needs much tighter current-query bounds. The live-maximum grant locates a target for a different cap.

## Device timing

The pilot compares the compact spectral route with the cheapest complete format per tile. Both arms use the native packed key and value formats with host decoding and an eight-tile Metal accumulator. Timed calls include the host gate, execution, synchronization, and certification of the emitted result. The comparison uses offsets 0, 382 and 383, which give the cold-start query, a 191-row warm suffix immediately before the last seal, and the query after that seal. [Matching source and device execution](device/README.md)

The Metal interval sums the command buffer execution intervals after completion. Wall time includes host decoding, submission and waits. Logical source bytes and explicitly copied staging bytes describe the implementation's accesses. A buffer-size report describes workspace reservations and device allocation rather than a hardware traffic count. [Apple Metal command timing](https://developer.apple.com/documentation/metal/mtlcommandbuffer/gpustarttime.md) · [Metal allocation property](https://developer.apple.com/documentation/metal/mtldevice/currentallocatedsize.md)

### Result

The M3 Max experiment ran 24 paired trials per phase and alternated which owner went first. Both arms returned certified FP32. The untimed BF16 diagnostic for the complete seal call reached a 5.0304% bound, above the 5% limit. Matching the two timed output formats kept that cast issue out of the latency comparison. The independent review checked all 24 emitted head vectors against the original dense inputs. [Device checks](device/verified.json.gz) · [Independent review](review/README.md#independent-check-of-emitted-words)

| Offset and phase | Rolling packed reader savings | Complete p95 | Rolling p95 | Paired median rolling − complete | Rolling faster |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 cold | 992,000 B | 1,512.94 ms | 1,965.40 ms | +447.11 ms | 0/24 |
| 382 warm | 1,076,736 B | 536.46 ms | 536.23 ms | +5.75 ms | 8/24 |
| 383 seal | 1,694,464 B | 533.26 ms | 541.66 ms | +0.35 ms | 8/24 |

The seal explains why skipping packed data can yield little execution benefit. Rolling skipped 509 raw refinements. Both arms still inflated 1,022 Deflate frames and staged 33,521,664 B of decoded values. Rolling also staged 260,608 B of centroids. Each path made 64 synchronized GPU submissions and paid for a separate binary64 host numerator to certify its emitted words. The fixed Metal buffers requested 561,184 B. At the warm call the tracked incremental host peaks were 803,295 B rolling and 802,075 B complete. [Staging and workspace accounting](device/README.md#bytes-and-workspace)

**Decision.** End this implementation's serving pilot before closed-loop generation. Despite smaller packed reads and nearly equal marginal warm p95, the paired trials show no consistent speedup. A matched warm call with fused decoding and a cheaper sound emitted-output guard would be the next timing check if that implementation becomes available. [Paired trials](device/integrated.json.gz)

The projection result applies to this frozen basis and these two endpoints. The device result applies to this staged host/Metal reader at the three sampled calls. [Independent two-pilot checks](review/README.md)
