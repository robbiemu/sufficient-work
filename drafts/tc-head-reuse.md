# When a head-row saving survives shared repair

In the [T2 comparison](../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md), a cold four-query screen could certify 450 of 4,608 prose signs at its largest cap, yet skipped only **four** complete candidate rows. Its exact probes and validation setup cost more than the saved dense work. Reusing a candidate partition skipped 1,035 complete rows. Retaining class identities and tail bounds increased that number to 1,143. Paying for either candidate scan solely to answer this one panel lost time. The [two-request experiment](tc-online-reuse.md) asks whether a cache built during a necessary first call can pay for itself.

## Common comparison

Use the public Qwen code and prose panels, 1,152 candidates, $C=151{,}936$ classes, width 896 and four validation queries. At the principal offset these have indices 0, 12, 24, 36. Accept when $H(p-e_y)^\top(q-e_t)>0$ with exact feature dot $H$. All final flags matched the separately guarded FP64 comparison under the [arithmetic contract](tc-strict-product.md), with 2,876 accepts on code and 3,265 on prose. The FP32 control computes all pairs. Any unresolved candidate triggers a full FP64 reread shared across queries. For all screens, if even one query remains undecided, call the same guarded FP32 control on that candidate and charge all of its rereads. No measured case needed additional exact repair. Timed runs check deterministic work and results. The artifacts contain totals, masks as digests and samples. They do not contain the underlying trace arrays.

One numerical thread on Spark CPU, one warm-up, three rotated measurements. Count one length-896 head dot as one product regardless of precision. On a screen with $B$ incomplete candidates and $W$ wide repairs, add $(B+W)C$ products to all candidate probes and setup products. If $B>0$, also charge another $4C$ validation products and another norm scan. Thus even pairs already decided can be recomputed. The saved full-pair count is $4(1152-B)$. All paths form feature dots. Early sign tests repair a feature dot with an exact integer product when its FP64 sign is uncertain. Timings include all arithmetic, setup, gathers, classification and repair, starting with resident checked inputs. Initial input checks, file I/O, reference generation and comparison of returns are separate. The norm scan is charged in the total even when the scan is also measured for a resident-state comparison.

## Cold and partition-only controls

The [cold rule](strict-head-signs.md) needs the top $k+1$ off-label validation logits in exact order. The [implementation](../scripts/replay_tc_t2_signs.py) locates their computed boundary in FP64. With a common absolute error $r$, every true top entry has computed value at least that boundary minus $2r$. Round the subtraction down, recompute the entire possible set in exact lattice arithmetic and sort it with a deterministic ID tie break. This also handles an exact tie across the boundary. The observed refinement counts were 36, 260 and 2,052 products at $k=8,64,512$, on top of $4C$ for the initial scan. The tables need 864, 6,240 and 49,248 bytes in a packed representation with 4-byte IDs and 20-byte signed logits scaled by $2^{110}$. The Python implementation holds pairs of objects and fractions. The packed counts exclude that overhead and the initial full validation arrays. Exact candidate probes are shared by ID across the panel. An excessive exponent in the surplus bound requests fallback.

The partition screen pays $1152C=175{,}030{,}272$ FP64 products to retain the shifted maximum, partition and radius factor, 24 bytes per candidate or 27,648 bytes. Let $q^0$ be the validation distribution zeroed at $t$, $Q=\sum q^0_i$ and $J$ the union of validation labels and the $k$ largest computed off-label validation entries for each query. For $y\ne t$ use the **unmodified** $p$. The unscaled alignment is
$$
 \sum_{i\in J}p_i q_i^0 - p_t Q - q_y^0
       +\sum_{i\notin J}p_i q_i^0 .
$$
The last term lies between zero and $(1-\sum_{i\in J}p_i)\max_{i\notin J}q_i^0$. Subtract a lower bound on the inspected mass from one, rounding up. The $H=0$ and $y=t$ shortcuts apply separately. The computed IDs need no exact ranking, since the bound uses the maximum of the actual complement.

Use the same lane order, repeated anchor and partition on the gathered rows. With $s=1+2^{-32}$ and $F=s/(1-r)$ for FP64 radius $r\le10^{-4}$, the [mass bound](tc-strict-product.md) encloses a normalized entry or off-label sum within a multiplicative factor $F^2$ in either direction. The log allowances from positive reductions and divisions are less than the slack from these factors. In detail a product of two normalized entries and a further positive reduction costs at most $4\cdot2^{-38}+5\cdot2^{-35}+32\cdot2^{-53}<2^{-32}$ beyond the logit contributions. Set $G=F_x^2F_v^2$. Lower-bound the inspected candidate mass by its computed sum divided by $F_x^2s$ and rounded down. Test the computed inspected positive term against the negative term inflated by $G^2s$, or inflate the positive upper bound by $G^2s$ and compare to the negative term. These strict tests certify the sign before multiplying by $H$. The final $s$ covers comparison arithmetic. The [ranked variant](tc-ranked-tail.md) changes both the stored information and the treatment of the candidate label.

The unions have sizes 30, 215 and 1,679. The respective query payloads are 4,862,320, 4,863,800 and 4,875,512 bytes, plus 107,520, 770,560 and 6,017,536 bytes of gathered weights. The head maximum norm is one more binary64 scalar. Temporary tiles and allocator overhead are separate.

| Panel | Method | Early yes / no | Complete rows | Candidate probes | Reread probes in FP32 | Wide rows | Total products | Total s | Resident s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Code | Dense | 0 / 0 | 0 | 0 | 0 | 5 | 176,397,696 | 11.760 | 11.658 |
| Code | Cold 8 | 44 / 91 | 0 | 510 | 510 | 5 | 177,005,986 | 12.021 | 11.818 |
| Code | Cold 64 | 44 / 120 | 0 | 8,364 | 8,364 | 5 | 177,014,064 | 12.940 | 12.736 |
| Code | Cold 512 | 44 / 144 | 0 | 131,819 | 131,819 | 5 | 177,139,311 | 27.062 | 26.858 |
| Code | Partition 8 | 2,122 / 815 | 341 | 34,560 | 24,330 | 5 | 300,260,096 | 30.484 | 8.390 |
| Code | Partition 64 | 2,442 / 1,211 | 619 | 247,680 | 114,595 | 5 | 258,235,008 | 27.718 | 5.621 |
| Code | Partition 512 | 2,635 / 1,475 | 872 | 1,934,208 | 470,120 | 4 | 221,329,792 | 25.362 | 3.273 |
| Prose | Dense | 0 / 0 | 0 | 0 | 0 | 9 | 177,005,440 | 11.853 | 11.751 |
| Prose | Cold 8 | 106 / 185 | 0 | 1,174 | 1,174 | 9 | 177,614,394 | 12.189 | 11.984 |
| Prose | Cold 64 | 106 / 286 | 4 | 15,487 | 15,399 | 9 | 177,021,187 | 13.814 | 13.611 |
| Prose | Cold 512 | 106 / 344 | 4 | 184,221 | 184,133 | 9 | 177,191,713 | 32.937 | 32.732 |
| Prose | Partition 8 | 2,889 / 621 | 467 | 34,560 | 20,550 | 9 | 281,723,904 | 29.331 | 7.204 |
| Prose | Partition 64 | 3,135 / 1,045 | 844 | 247,680 | 66,220 | 9 | 224,657,152 | 25.580 | 3.446 |
| Prose | Partition 512 | 3,213 / 1,222 | 1,035 | 1,934,208 | 196,443 | 5 | 196,716,160 | 23.776 | 1.674 |

Resident time removes only cache construction and both measured norm scans, where applicable. It keeps query setup and all repairs. Cold 512 spent 14.913 s and 20.732 s in the screen. Partition 512 spent 21.881 s and 21.896 s constructing the partitions. Input checks add 0.256 s on each. These [code](../artifacts/tc-decision-sprint/t-sign-final-public_code-4.json) and [prose](../artifacts/tc-decision-sprint/t-sign-final-public_prose-4.json) receipts include all norm, probe, reread and repair counts. The 44 and 106 direct shortcuts are counted among the early decisions of each screen. The guarded dense comparator performs all pairs. For example on prose at cold 512, skipping four candidates saves 607,744 products. Repeating the four validation queries spends exactly that much. The 184,221 probes and 2,052 refinements account for the entire excess of 186,273 products.

## More retained state

Keep 512 candidate entries, their IDs, 18 dyadic tail blocks and four scalars, totaling 7,446,528 bytes across candidates. Probe only the validation labels ($L=0$), or include 512 off-label IDs per validation query ($L=512$). The first setting gathers four rows. In the second the unions have sizes 1,679 and 1,871 at offsets zero and one. The latter panel uses indices 1, 13, 25, 37 with the identical candidate cache. At $L=512$ query state occupies 5,484,344 and 5,485,880 bytes, plus 6,017,536 and 6,705,664 gathered weight bytes. The label-only control needs 5,470,944 and 14,336 bytes respectively for state and weights, at either offset.

| Panel / offset | $L$ | Early pairs | Complete rows | Single-block complete rows | Wide rows | Products after setup | Total products | Total s | Resident s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Code 0 | 0 | 4,386 | 994 | 991 | 4 | 25,833,728 | 200,864,000 | 26.405 | 1.762 |
| Code 0 | 512 | 4,579 | 1,125 | 1,119 | 3 | 7,707,776 | 182,738,048 | 25.408 | 0.766 |
| Prose 0 | 0 | 4,509 | 1,072 | 1,064 | 5 | 14,134,656 | 189,164,928 | 25.722 | 1.026 |
| Prose 0 | 512 | 4,599 | 1,143 | 1,136 | 2 | 4,820,992 | 179,851,264 | 25.241 | 0.545 |
| Code 1 | 0 | 4,151 | 807 | 793 | 2 | 53,941,888 | 228,972,160 | 28.029 | 3.449 |
| Code 1 | 512 | 4,538 | 1,088 | 1,060 | 1 | 13,246,720 | 188,276,992 | 25.643 | 1.062 |
| Prose 1 | 0 | 4,305 | 881 | 876 | 6 | 43,306,368 | 218,336,640 | 27.719 | 3.032 |
| Prose 1 | 512 | 4,578 | 1,122 | 1,104 | 4 | 8,536,704 | 183,566,976 | 25.550 | 0.864 |

At offset zero, $L=512$ and the same probe rule, the single-block ranked test exceeds the partition control by 247 and 101 complete rows, compared with 253 and 108 for the dyadic test. These are net count differences. The ranked variant also handles the candidate label differently. Only the single-block versus dyadic comparison isolates the tail bound. Dyadic blocks add 7 and 7 **pairs**, rising to 35 and 18 at offset one. No single-only success occurred. This ablation compares decisions on the same arrays and has no separate runtime measurement. The [small checks](../artifacts/tc-decision-sprint/t-ranked-test.json) give a case where the dyadic bound alone succeeds and check a near tie. Ranked cache construction takes 24.40–24.52 s. Including the initial norm scan makes setup 24.49–24.61 s. The FP64 reference accepted 2,367 and 3,161 pairs at offset one. The dense, partition and ranked runs used the same scorer but the ranked runs were timed separately. Only offset zero has the full dense and partition comparisons. These data motivated the cheaper one-block cache in the [subsequent online experiment](tc-online-reuse.md).

[Code 0](../artifacts/tc-decision-sprint/t-ranked-public_code-0.json) · [Prose 0](../artifacts/tc-decision-sprint/t-ranked-public_prose-0.json) · [Code 1](../artifacts/tc-decision-sprint/t-ranked-public_code-1.json) · [Prose 1](../artifacts/tc-decision-sprint/t-ranked-public_prose-1.json) · [Experiment plan](../artifacts/tc-decision-sprint/extensions.md)
