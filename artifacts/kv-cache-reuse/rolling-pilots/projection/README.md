# Frozen projection cap on two 64K queries

The one-line rank-31 projection proposed every sealed key at both SmolLM3 PG-19 layer-17 endpoints. At the final query, it paid 17,814,144 K bytes to recover 317 exact hits. The physical signed selective reader paid 4,534,272 K bytes for the same first entries and heavy events. Both endpoints failed the frozen strict-win gate. [Frozen protocol](protocol.md) · [Exact receipts](projection-receipt.json)

| KV group 0, same primary addressed tape | First query | Last query |
| --- | ---: | ---: |
| Captured offset / absolute position | 0 / 65,088 | 383 / 65,471 |
| Sealed rows / exact tail rows | 65,024 / 65 | 65,408 / 64 |
| Four head stopping levels | 39, 39, 31, 38 | 32, 36, 32, 43 |
| Actual sampled rows | 514 | 317 |
| Projection proposals / false proposals | 65,024 / 64,510 | 65,408 / 65,091 |
| Exact pivot rows / unique pivot-and-sample rows | 65,024 / 65,024 | 65,408 / 65,408 |
| Distinct 128-B node reads | 8,121 | 8,167 |
| Basis / node-header bytes | 7,936 / 1,039,488 | 7,936 / 1,045,376 |
| Raw sealed-key reveals / exact tail bytes | 16,646,144 / 16,640 | 16,744,448 / 16,384 |
| Charged raw K bytes | 17,710,208 | 17,814,144 |
| Charged K bytes with signed random reveals | 11,838,464 | 11,907,456 |
| Physical signed selective K bytes | 4,611,840 | 4,534,272 |
| Complete physical signed K bytes | 10,791,040 | 10,854,144 |
| Effective cap excess over true leaf maximum, median / p95 logits | 52.87 / 60.60 | 52.96 / 60.34 |
| Free live leaf maxima and pivot, realized proposals | 2,710 | 1,071 |

The fit used all 384 group-0 query vectors for each sharing head from the separate 32K PG-19 book 55871. The 64K test uses book 37702. The first 31 principal components of the uncentered training queries captured 93.53% of their energy. Quantizing that basis to signed int16 gives 7,936 bytes. The corrected dot decomposition in the protocol handles the quantized basis's departure from orthonormality. On the held-out heads, the residual norm was 76.8–90.6% of the query norm. The replay checked all four upper scores at every existing node against the enclosed maximum over every member key. [Training receipt](freeze.json) · [Stored basis](basis.i16) · [Packer and charged reader](replay_projection.py)

On the first 16-row leaf at the final query, the first head's exact maximum was 3.85524 and its cap was 34.07957. The group proposed all 16 rows and sampled one. Every other leaf also assigned the group's maximum admission probability of one at the attained thresholds. Supplying the pivot therefore leaves the same raw-reveal bill. Even with free headers, the raw reveals and tail alone cost 16,760,832 B on that query. With this pilot's headers and basis charged and the pivot supplied, a strict win allows 13,216 false proposals, or 13,533 proposals in total. At least 51,875 rows would have to be rejected. The earlier 996-false-row allowance retained the older 4,181,504-B box headers and supplied the pivot and lookup. Supplying true live leaf maxima yielded 1,071 proposals. A causal bound approaching those maxima still needs to fund its pivot. The frozen projection stops at the two-endpoint screen. [Per-call masks](address-masks.json.gz) · [Exact receipts and old margin](projection-receipt.json)

## Publication through three seals

Each append adds complete 16-row leaves and immutable dyadic parents. The writer keeps one pending 128-B left child per level and reached 11 pending records. Each record contains 31 binary16 lower bounds, 31 upper bounds, one upper residual norm and two padding bytes. Each parent merges its children's stored extrema and maximum radius. The exact first/last leaf bytes at cold and every seal and the final stream digests appear in the receipt.

| Phase | Sealed rows | New leaf / internal records | Node writes, B | Resident nodes + basis, B | Separate raw key input read, B | Both-child backing reads without cached carries, B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cold | 65,024 | 4,064 / 4,057 | 1,039,488 | 1,047,424 | 16,646,144 | 1,038,592 |
| Seal 1 | 65,152 | 8 / 7 | 1,920 | 1,049,344 | 32,768 | 1,792 |
| Seal 2 | 65,280 | 8 / 8 | 2,048 | 1,051,392 | 32,768 | 2,048 |
| Seal 3 | 65,408 | 8 / 7 | 1,920 | 1,053,312 | 32,768 | 1,792 |

The basis publishes once for 7,936 B. A standalone writer with a fresh basis load, separate key input reads and two child reads per merge costs 18,740,096, 44,416, 44,800 and 44,416 B in these phases, including node writes and the initial basis publication. A writer fused with ordinary key append can use arriving keys and cached carries. The primary directly addressed raw backing itself stores 256 B per sealed row and publishes 32,768 B per new 128 keys. Its last sealed backing occupies 16,744,448 B, in addition to the 1,053,312-B index. The signed random-reveal arm uses the existing signed backing. The common value-norm prefix adds eight logical bytes per 128 rows, one 128-B standalone write per seal, and one 128-B query read. Common sampled-plus-tail V reads were 148,224 and 97,536 B. [Writer receipt](projection-receipt.json)

## Replay

The packet uses Python 3.12 and NumPy 2.5.5. Set REPO to the checkout, PACKET to this directory, PYTHON to that interpreter, and CAPTURE to the fresh native capture root. Set STAGED to a new scratch path. The two selected histories must contain their full layer archives. Staging supplies the published manifest bytes needed to reproduce the frozen training digest. The archive hashes pin the 32K training book and distinct 64K evaluation book from revision `0fe489fd2f3bea791e9d3ffec4b6efe502b0a82a`. [Capture and staging recipe](../../rolling-generalization/capture/README.md#stage-a-verified-recapture)

~~~sh
rtk proxy "$PYTHON" -B "$REPO/artifacts/kv-cache-reuse/rolling-generalization/capture/stage_recapture.py" \
  "$CAPTURE" "$STAGED" --case smollm3-pg19-32768 --case smollm3-pg19-65536
RAW="$STAGED/raw/smollm3"
OUT=$(rtk proxy mktemp -d)
rtk proxy "$PYTHON" -B "$PACKET/freeze_projection.py" "$RAW/pg19-32768/layer_17.npz" "$OUT"
rtk proxy cmp "$OUT/freeze.json" "$PACKET/freeze.json"
rtk proxy cmp "$OUT/basis.i16" "$PACKET/basis.i16"
rtk proxy cp "$PACKET/protocol.md" "$OUT/protocol.md"
rtk proxy "$PYTHON" -B "$PACKET/replay_projection.py" "$REPO" "$RAW/pg19-65536/layer_17.npz" "$OUT" "$OUT"
rtk proxy cmp "$OUT/projection-receipt.json" "$PACKET/projection-receipt.json"
rtk proxy cmp "$OUT/address-masks.json.gz" "$PACKET/address-masks.json.gz"
~~~

The reader copies serialized cap records at implicit dyadic addresses and purchases raw keys from direct row addresses. Its best-first pivot uses the same cap and agrees bit-for-bit with the dense shift. At the terminal cut, an addressed-clock traversal purchases the union of all sampling addresses needed by the monotone grid. Replaying the stopping test from the purchased events and values recovers all four adaptive stops, the censored first-entry and heavy masks and complete sampled union. A separate physical signed comparator serializes the real metadata, signed prefixes and mantissa bands and pays for its own pivot on both queries. The grant arm supplies the pivot. These are unique aligned reads with retained per-query working state. Device time and spills require a separate measurement.
