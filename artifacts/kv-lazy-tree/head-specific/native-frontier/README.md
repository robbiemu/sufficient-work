# Native query width and band costs

These diagnostics check conditions for the head-specific bank on native BF16 Qwen2.5-1.5B-Instruct operands. The rank check uses the first 64 queries and 1,024 evenly spaced keys from the prefix sealed before the first query. This fixed subset makes both its score-width packing and rank tests favorable to the cache. The fourth 32K capture panel fits the layer-0 and layer-27 projections, and the separate seventh panel evaluates them. The original 12 growing layer-13 trajectories fit the layer-13 projections, and the separate 64-step holdout evaluates them. Every input file matches its pinned capture hash. [Seventh capture pin](../../../rekv-engineering/panel/pins/manifest.json) · [Layer-13 holdout pin](../../../kv-cache-reuse/layer13-holdout/manifest.json)

## Necessary width and rank

The span of ((q-q')^	op k_i/sqrt{128}) over keys is a seminorm of the difference of queries. If two queries both fit one anchor at residual score span at most $\delta$, the triangle inequality bounds their mutual span by $2\delta$. A pairwise packing above $2\log 2$ therefore lower-bounds the number of anchor columns needed by this one-anchor-per-query, whole-pool distortion criterion. In layer 13, all 144 tested history/head combinations separate all 64 queries. The median packing size at layers 0 and 27 is also 64. Exact integer BF16 witnesses certify 2,016 pairs at layer 13, 2,016 at layer 27 and 1,891 at layer 0 for three representative heads, with mutual score span above 7/5. [Packing and projection receipts](seventh-cover.json.gz) · [Layer-13 receipt](thirteen-cover.json.gz) · [Exact witness check](check_cover_witness.py)

For an affine $r$-dimensional query fit, the doubly centered query-by-key score approximation matrix has rank at most $r$. If every residual row has span at most $\delta$, its variance across keys is at most $\delta^2/4$. Double centering can only lower the residual's Frobenius norm. The singular-value tail of the doubly centered native matrix is therefore a lower bound on the error of any such fit. An affine rank less than the threshold in the table cannot attain $\delta=\log 2$ for all 64 queries of that history/head on even the sampled keys. The p95s are order statistics across captured history/head combinations.

| Layer and workload | Median necessary affine rank | p95 necessary affine rank | Score-aware rank-64 PCA p95 residual span |
| --- | ---: | ---: | ---: |
| 0 PG-19 | 29 | 44 | 4.97 |
| 0 RULER | 28 | 43 | 14.95 |
| 13 PG-19 | 20 | 26 | 6.60 |
| 13 RULER | 21 | 26 | 6.56 |
| 27 PG-19 | 14 | 25 | 3.36 |
| 27 RULER | 15 | 26 | 5.89 |

The necessary-rank result uses unrestricted affine fits separately for each captured head and immutable pool. The two PCA fits use only calibration operands. The score-aware fit whitens the query metric using the calibration key covariance. These conclusions apply to score-span distortion and a direct anchor bank. They leave local covers, other summaries and narrower live query families open.

## Head-specific bucket traffic

Fix the seventh-panel stopping levels and exact pivot from the published 256 first-entry calls. Within each head's fixed anchor-score bands, grant either the exact current maximum or the maximum from a stored BF16 coordinate box and the anchor bin endpoints. For the strongest grant, form the bands from the current query, which would itself require new score information. In a bucket of $m$ rows with proposal cutoff $p<1/2$, a unit-rate Poisson process over each row's mark timeline gives probability (p) of reaching its first point before $-\log(1-p)$. Generate independent proposal points in each head's row-time slab, and discard proposals in the already covered interval for that row before reading a key. The diagnostic grants the inverse row-to-bucket lookup used for this discard. The remaining points have the per-row Poisson law on the union of the slabs. List reads include discarded proposals. The raw-read probability for their union at granted thresholds is the greatest cutoff, or one if a heavy bucket resolves the whole row. A line of $b$ row IDs in a single head bucket is reached with probability $1-(1-p)^b$; a heavy bucket reads all IDs. Charge 128-byte lines and bucket metadata, then compare to the archived signed key reader. The diagnostic grants fixed stop and pivot information, credits within-call line reuse and gives no measured adaptive execution cost.

The bucket test keeps the offset-zero anchor query and evaluates its bands on each call's current sealed prefix. RULER queries cross seals in this panel. The rank test instead keeps its original key subset fixed. The bucket comparison grants building and extending the bands. Its coordinate-box path uses a binary64 oracle clamp for roundoff within $10^{-10}$, so the quoted costs are diagnostics for tightness and byte margin, with no directed cap guarantee implied.

| Half-logit band at each head | Expected-byte wins / 256 | p95 modeled read fraction of raw BF16 K | p05 margin to signed reader |
| --- | ---: | ---: | ---: |
| Current bands with free actual maxima | 256 | 26.9% | +48.47 B/pool row |
| Cold-query bands with free actual maxima | 35 | 109.4% | −176.25 B/pool row |
| Cold-query bands with paid BF16 box | 32 | 119.1% | −216.69 B/pool row |

Giving each row the minimum cap over every earlier native query’s bands, with exact live maxima and all index reads waived, improves this diagnostic to 142 wins in 224 later calls. The p95 modeled raw-key read fraction stays at 91.5% on PG-19 layer 27 and 79.4% on RULER layer 27. Allowing high-probability rows to follow their exact bound without the whole-bucket branch gives 154 wins. After offset zero, the cold exact bands win only 3 of 224 calls at half-logit width, and the paid boxes win zero. The cost obstacle is obtaining tight live bands, especially in layer 27, even with freely chosen earlier anchors. The separate implementation recomputed representative rank and score-span tests, cold and live bucket traffic, and the all-earlier-bands grant. [Independent check](independent_check.py) [Bucket receipts](seventh-buckets-fixed.json.gz) · [All earlier bands grant](seventh-prior-bands.json.gz) · [Signed reader](../../../kv-key-discovery/README.md)

## Reproduce

Use Python 3.12.10 and NumPy 2.5.5 with one BLAS thread. Set the path variables to the checkout and the capture roots accompanying the named manifests. Unpack a cover receipt with `rtk proxy gzip -cd` before the exact witness check.

```sh
rtk proxy "$PYTHON" -B "$PACKET/bucket_frontier.py" "$REPO" "$SEVENTH_BF16" "$OUT/seventh-buckets.json"
rtk proxy "$PYTHON" -B "$PACKET/prior_bands.py" "$REPO" "$SEVENTH_BF16" "$OUT/seventh-prior-bands.json"
rtk proxy "$PYTHON" -B "$PACKET/query_cover.py" \
  "$REPO/artifacts/rekv-solve/directional/resident/fourth/pins/manifest.json" "$FOURTH_BF16" \
  "$REPO/artifacts/rekv-engineering/panel/pins/manifest.json" "$SEVENTH_BF16" "$OUT/seventh-cover.json"
rtk proxy "$PYTHON" -B "$PACKET/query_cover.py" \
  "$REPO/artifacts/kv-cache-reuse/growing-layer13/manifest.json" "$LAYER13_SOURCE_BF16" \
  "$REPO/artifacts/kv-cache-reuse/layer13-holdout/manifest.json" "$LAYER13_TRANSFER_BF16" "$OUT/thirteen-cover.json"
rtk proxy "$PYTHON" -B "$PACKET/check_cover_witness.py" "$SEVENTH_BF16" "$OUT/seventh-cover.json" 27 pg19-test-28988-32768 0
```

The independent check reads the included compressed receipts and the two pinned capture roots.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/independent_check.py" "$REPO" "$SEVENTH_BF16" "$LAYER13_TRANSFER_BF16"
~~~
