# Ordered directional postings on the frozen SmolLM3 endpoints

A paid index in a head-specific phase-trained frame reproduces the complete directed exact-sampling transcripts and issued FP32 words at PG-19 64K layer 17, group 0, offsets 0 and 383. Its two-stream conjunction and exact raw refinement also manufacture the same exhaustive high-row lists at cutoff 2⁻¹⁸. Both uses lose on query bytes alone. The phase-aligned joint geometry is substantially better for the pivot than native coordinate order under an optimistic box test, yet independent sorted dimensions still lose at the smaller marks. 

| Measured quantity | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Exact query K, small-mark cutoff 1/16 | 18,571,520 B | 17,408,256 B |
| Exact query directory | 142,208 B | 142,464 B |
| Exact query postings | 1,966,976 B | 1,811,328 B |
| Exact query raw K, sealed and suffix | 16,462,336 B | 15,454,464 B |
| Exact query K by the end of pivot search | 11,606,400 B | 7,948,032 B |
| Exact query sealed rows bought for pivot | 40,486 | 27,433 |
| Exact query sampled and suffix V | 148,224 B | 97,536 B |
| Addressed chronological mark states | 129,803 | 126,955 |
| Matched split K | 3,609,984 B | 3,418,240 B |
| 2⁻¹⁸ high-score candidates seen by the raw checker | 65,013 | 64,931 |
| Exhaustive 2⁻¹⁸ list after checker | 8,027 | 5,234 |
| Extra discovery K above the existing audit and list delivery | 16,265,728 B | 16,897,664 B |
| Available extra discovery K+V before the split tie | 968,448 B | 1,522,176 B |

A common 128 B value norm is charged in the exact replay. The upper bounds for the emitted exact-sampling FP32 words reach 4.8771% and 4.8756% of original weighted value RMS. The cutoff was 1/16 at every armed level. The reader receives no attained levels. The existing 2⁻¹⁸ issuer uses the original audit seed, draws, omission bounds, levels and emitted words. The raw page cache actually serves both the manufacture and audit paths, and overlap is counted once. The dense exact-dot observer runs after the issued calls and confirms complete set equality at the 2⁻¹⁸ cutoff. [Paid receipt](paid-polar-r2.json)

## Construction and scope

The writer fits a distinct frame for each head at public RoPE phases 65,088 and 65,471. It uses only the cold sealed keys for the covariance and centers. The means of external canonical query vectors transported to the public phases supply the first axes. The rest of each fitted basis comes from the residual projection SVD. The five calibration archives are independent of the live PG-19 64K queries. Each frozen phase/head stream uses eight anchors picked at evenly spaced offsets from RULER 64K and eight fixed radii. The reader chooses two admitted cones by the smallest certified relative residual norm.

Write the q coefficient vector in the frame as \(w=\alpha a+r\), with \(\alpha>0\) and \(\|r\|_2\le\alpha\rho\). The signed dyadic solve has an exactly checked native residual \(e=q-B^Tw\). Write \(x=Bk\), and let \(c\) be the published dyadic frame center. The writer publishes an upper endpoint \(z\) of \(a^T(x-c)+\rho\|x-c\|_2\). The reader obtains

\[
q^Tk\le w^Tc+\alpha z+\max_{i\text{ sealed}} e^Tk_i,
\]

where the last term is bounded by the purchased native extrema. Alpha and the endpoints have exact dyadic encodings. The residual cone test uses squared integers. Radius construction bounds the norm outward before rounding the combined score up on the 2⁻⁷ lattice. The binary-search cut is in exact native-dot units. The ln(2) interval is checked with a positive rational series and a geometric remainder. The verification routine separately tests the squared norm inequality, projected dyadic parameters, sorted IDs, exact live-row cap, and the two-stream exhaustive cut. It also compares the appended merged runs with direct reconstruction. [Packed reader](paid_polar.py) · [Integer replay](verify_posts.py) · [Integer receipt](verified-posts.json)

The two prefix tests must cover the same head at the same cutoff. Each upper independently dominates the head score, so any row truly above the cutoff lies in their intersection. Then take the union across heads. For example, use \(q=(1,1)\), anchors \((1,0),(0,1)\), center zero and both \(\alpha=\rho=1\). At cutoff 2.4 the first test admits rows \((2,0),(1.5,1.5)\), and the second admits \((0,2),(1.5,1.5)\). Their intersection contains the one truly high row. If different heads test \((2,0),(0,2)\) at cutoff 1, each head sees one high row, and intersecting the head sets loses both. If a query yields no admitted cone the reader returns the full run.

The cost is sensitive to the length of each transferred prefix. If a cone's cap exceeds the exact score by at most \(\Delta\) logits on its run, a posting in its prefix for normalized weight \(c\) has true normalized weight at least \(ce^{-\Delta}\). Its length is therefore at most \(e^\Delta\sum_i w_i/c\), with the sum taken over the run. A similar bound applies to the pivot prefix if the paid incumbent is within \(\eta\) logits of the true pivot, with bound \(e^{\Delta+\eta}\sum_i w_i\). Two intersected prefixes each require their own posting reads. For a fixed terminal level, the exact small-mark route balances the latter read family at \(c=t\tau\) against \(tn\) expected low marks. A transfer bound that stays sublinear needs separate control of the certified slack, mass profile, pivot gap and stopping horizon. The charged decoder measurements show that this geometry's slack does not provide those conditions on the two endpoints.

Pivot reads row zero and the exact suffix as incumbents, buys all still-possible ties or improvements, and retains the exact maxima. For a level \(\tau_h\), enumerate chronological marks at or below \(t\), and acquire the union of these rows and the rows in head \(h\)'s certified prefix intersection at normalized weight \(t\tau_h\). An omitted row has weight below \(t\tau_h\) and mark above \(t\), which certifies exclusion. The directed checks then use the paid operands and the existing first-entry gate. This is an assertion-enabled BF16 lattice experiment with 16-bit row addresses. The report prices 128-byte transferred persistent lines with retention across the call. The reader additionally reports its score and event array size and the exposed clock states. Timing and device scratch traffic remain unmeasured.

## Write and read accounting

Every physically stored posting takes four bytes, with a signed score endpoint and a uint16 chronological ID. Each run is aligned and holds 128-row multiples. The root directory and one descriptor per active run are transferred together with the selected phase basis, anchors, radii, center and raw rail records. Each source stream independently seeks its threshold. The query union retains repeated posting lines and raw addresses across levels. The two resident phase banks cost 133,453,568 B at cold and 134,240,512 B after the third seal, before the shared BF16 backing.

The cold fit uses the incoming raw keys as they are written to backing. Posting publication then rereads that backing once to form both banks. This amounts to 166,745,856 B of fused K-side cold publication. The three seals transfer 298,240 B, 1,347,584 B and 298,240 B, respectively. The center carry materializes the new leaf, reads both child runs, writes the merged run and replaces root metadata. Add a cold input pass if the fit cannot use the incoming keys, or 32,768 B per unfused seal. These numbers assume readers have released retired generations when resident bytes are counted. The shared value input and norm publication are separate.

## Optimistic controls

Query-independent projection axes improve a marginal threshold but do not retain the joint score. The floor grants every projected coordinate and the exact normalization pivot and attained levels. After buying \(r\) rows, an unresolved row box must contain at least the \((r+1)\)st signed projection in each dimension. The oracle also grants the minimum exact signed residual on the whole run, even if its row was bought. For posting depths \(d_j\), the same box test implies \(\sum_j d_j\ge(\sum_j\min_d(td+x_j(d))+e_{\min}-T)/t\) for any \(t>0\), where \(T\) is the relaxed upper integer score cutoff. The replay tests fixed integer powers of two for \(t\). It grants any choice of depths, inter-head reuse, arbitrary pre-purchases and metadata. It permits a raw-only completion of any fully bought run. The resulting lower bounds apply to a residual coordinate-box reader backed by direct BF16 reveals. Geometries using other joint information have their own costs.

| Best granted box floor across the tested frames, B | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Exact pivot with four-byte postings and suffix | 927,128 | 700,452 |
| 1/16 terminal high set, including postings and suffix | 4,067,496 | 3,478,588 |
| 1/32 terminal high set, including postings and suffix | 4,446,476 | 3,821,300 |
| 2⁻¹⁸ high set, including postings and suffix | 5,825,448 | 5,162,060 |

Before posting charges at the 1/16 cutoff, the cold floor still needs 14,434 raw sealed rows and costs 3,711,744 B with suffix. The warm floor needs 12,522 and costs 3,222,016 B raw and suffix. At 2⁻¹⁸, after granting 2,048 audit-row overlaps, the floor costs at least 2,706,432 and 2,894,080 B in extra direct key bytes alone. [Coordinate-threshold receipt](threshold-floor-r2.json)

A separate tree over 8-row and larger contiguous rank intervals grants an exact live maximum per bought node. With 128 B per node and direct K for the surviving leaves, the best 1/16 grant costs 840,816 B and 521,808 B before low-mark addresses, directory and pivot. It reaches 2,444 and 1,419 raw rows, compared with 1,148 and 674 truly high IDs. The two exact 64D half-support grants on the same family cost 997,088 and 632,768 B. With exact full score caps and raw leaf verification the 2⁻¹⁸ manufacture still takes 3,191,584 and 2,131,312 B of extra reads before pivot and directory. The tested fitted box/ball upper bounds need 52,396 and 48,347 raw rows in their cheapest 1/16 arms. A grant of up to 512 balanced groups, one additional short warm group, an ideal continuum radius and intersection of 32 phase-transported calibration cones still leaves 42,964 and 32,938 high candidates at 1/16. Group metadata, append regrouping and postings are free in this last control.
[Rank interval diagnostics](rank-intervals.json) · [Grouped cone diagnostics](polar-cohorts.json)

The difference between the exact score support and computed radii is larger than the gap due to rounding or header packing. The remaining question from this ordering screen is whether the strong within-rank joint support can be published cheaply, or whether a different ordering can make a smaller paid directional description suffice.

## Reproduce

Run from the research worktree at base commit `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the prior rolling pilot artifacts. Set `ART` to this directory and set PY, RAW, CFG and OUT as in the [regional reader protocol](../../hull/protocol.md). The captures and config are pinned in the Python scripts and receipt. The software replay uses assertion-enabled Python 3.12.10 and NumPy 2.5.5.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export K_BOUND_EXACT=artifacts/kv-cache-reuse/rolling-pilots/bound-slack/exact
export K_SMOLLM3_CONFIG="$CFG" K_SMOLLM3_RAW="$RAW"
rtk proxy "$PY" -B "$ART/paid_polar.py" "$OUT/paid-polar-r2.json"
rtk proxy "$PY" -B "$ART/verify_posts.py" "$OUT/verified-posts.json"
rtk proxy "$PY" -B "$ART/threshold_floor.py" "$OUT/threshold-floor-r2.json" --dual
rtk proxy "$PY" -B "$ART/rank_intervals.py" "$OUT/rank-intervals.json"
rtk proxy "$PY" -B "$ART/polar_cohorts.py" "$OUT/polar-cohorts.json"
~~~

