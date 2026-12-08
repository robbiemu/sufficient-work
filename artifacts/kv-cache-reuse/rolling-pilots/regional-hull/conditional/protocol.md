# Quantized supports for 16 chronological rows

A 16-byte record bounds the scores of a 16-row block under the existing paired 384-byte parent. The 64K decoder pilot buys 3,065,088 B cold and 2,338,432 B at seal. It reproduces both archived shared-mark transcripts, stopping levels, exact canonical pivots and all four issued FP32 vectors. Its four-head directed error ceilings peak at 4.8771% cold and 4.8756% at seal of original weighted value RMS under the ideal mark law. Both outputs use the original threshold grid. [Addressed receipt](final64.json)

| 64K measurement | Cold | Seal |
|---|---:|---:|
| 16-row support bytes | 64,640 | 61,440 |
| Fine code bytes | 1,565,696 | 1,329,152 |
| Fine page rail bytes | 243,584 | 224,128 |
| Raw reveals and exact suffix K | 928,000 | 459,776 |
| Total K | 3,065,088 | 2,338,432 |
| Paired growing-frontier K | 3,441,152 | 2,755,968 |
| Matched split K | 3,609,984 | 3,418,240 |
| Full BF16 K | 16,662,784 | 16,760,832 |
| Fine rows / sealed rows | 48,928 / 65,024 | 41,536 / 65,408 |
| Whole frontier regions skipping fine codes | 9 / 254 | 30 / 256 |
| Common sampled and suffix V | 148,224 | 97,536 |

The remaining K bytes in the bill are 132,096 B for the selected phase bank, 97,536/98,304 B for its coarse frontier, 33,408 B for the fine bank and 128 B for the directory. The common value norm costs 128 B. Compact records save 376,064/417,536 B relative to paired frontier and 544,896/1,079,808 B relative to split. A separate replay checked exact raw K ID equality across the paired and conditional calls, including all 3,560/1,732 paid sealed keys. Physical traffic uses retained 128-byte lines. [Raw ID equality](raw-id-equality.json)

## Wire invariant

For each head in a full-width frontier region with stored center \(c\), the writer already computes outward projection and radius words \(s_i\ge a^T(k_i-c)\) and \(r_i\ge\|M^T(k_i-c)\|_2\). For each chronological block \(B\) of 16 rows, it stores the two signed int16 ceilings, at spacing \(2^{-7}\),

\[
T_1\ge\max_{i\in B}(s_i+r_i),\qquad T_4\ge\max_{i\in B}(s_i+4r_i).
\]

Stable arithmetic row addresses identify all entries. One line holds eight blocks. The query uses the exact lattice remainder \(q=\lambda a+Mu+e\), nonnegative \(\lambda\) and an outward norm \(U\ge\|u\|_2\). For \(\lambda\le U\le4\lambda\), every block row satisfies

\[
\lambda s_i+U r_i\le ((4\lambda-U)/3)T_1+((U-\lambda)/3)T_4.
\]

When \(U<\lambda\), the upper is \(\lambda T_1\) by radius monotonicity. When \(U>4\lambda\), the upper is \(\lambda T_4+(U-4\lambda)\bar r_R\), where the greatest retained radius in the parent chain bounds all original radii. This includes the case \(\lambda=0\). The reader adds the parent center score and the checked remainder times maximum native offset, with outward native logit scaling. Coefficients are exact fractions of the binary64 and dyadic query words, then enclosed for sign-aware directed products. The conditional block bound intersects the bought parent upper before choosing whether to open any fine code. A trailing region at width below the active level uses its already-purchased parent logic. [Reader and writer](conditional_hull.py)

A native fixture places sixteen copies of \(-3e_1\) and sixteen copies of \(+3e_1\) in a zero-centered 128-row region and gives the first head query \(e_1\). The parent cap is positive. One bought 128-byte support line gives the negative block an upper of \(-0.19818\) logits before any fine-code read. Exact signed comparison covers 3,212 rational combinations. A fixture growing from 16,256 to 16,384 sealed rows retires a 32,512 B old conditional bank, writes 32,768 B at the new width and lets a reader bound old blocks from its retained stream. An out-of-range conditional support disables sparse publication and charges the subsequent dense reread and sunk directory. [Fixtures](boundary.json)

## Growing queries and appends

Maintain the original width rule \(W\asymp\sqrt m\) with minimum 128. Keep both phase streams at the active width and retire earlier conditional generations after readers release them. One byte per covered row per phase suffices. The standalone raw inputs used to compute the added maxima are those of the original paired build. A new width computes the new summary words in that build. Both 64K phase streams occupy 130,048 B cold and 130,560 B at seal. The middle seal writes 512 B and its existing parent build rereads 32,768 B of old raw K. Compaction at width changes has a geometric build history at fixed dimension. All coarse levels together retain linear space and the combined regional builder keeps its logarithmic amortized work per arriving key.

Let \(S\) be the number of rows in frontier regions where some cap can challenge its exact suffix pivot lower bound. Let \(a_R\) bound the minimum mark in region \(R\) required for a descent at any fixed terminal horizon, including the floating comparison enclosure. Then sampling can buy a support line only after a 32-row ancestor within that line passed the mark test. Under ideal uniform marks, the expected number of bought conditional lines from sampling is at most

\[
\sum_R (|R|/128)\min(1,128a_R).
\]

The older fine-code bound uses width 16 and is at least this bound. Pivot accesses stay within the regions counted by \(S\). The compact frontier and trailing ancestors use \(O(m/W+\log W)\) records. Sufficient conditions for sublinear expected K and V bytes are \(S=o(m)\), \(\sum_R(|R|/16)\min(1,16a_R)=o(m)\), a sublinear suffix, and probability \(o(1)\) of dense replacement or horizon crossing. A fixed positive lower envelope on normalized weights at a fixed finite terminal threshold eventually makes expected exact per-row samples linear. The sparse conditions describe a growing family. The traced coarse and fine demand stays high.

## Ceiling slack and transfer

The retrospective screen supplied the attained thresholds and exact native-query maxima to the block comparison. With exact 16-row maxima, this test needs 724/324 fine blocks. Free per-block evaluation of the calibrated paired objective needs 3,037/2,588. Replacing those supports with the two cheap precomputed maxima needs 3,057/2,596. The addressed active-width replay needs 3,058/2,596, compared with the growing paired frontier's 3,887/3,483. The support arithmetic and layout explain a small fraction of the remaining gap. The query-specific exact 16-row grant from the original ladder bills 859,648/385,280 B after charging its query phase. Manufacturing that grant uses one sealed raw K scan. [Retrospective screen](screen.json)

| RULER-only calibration | Cold / seal K bytes | Cold / seal fine rows |
|---|---:|---:|
| 16K | 1,940,992 / 1,386,240 | 15,872 / 16,128 |
| 32K | 1,812,992 / 2,027,520 | 31,616 / 31,872 |
| 64K | 3,174,784 / 2,357,632 | 50,544 / 42,480 |

All six queries check the original words and 5% RMS target. At 16K and 32K the additional lines cost more than the fine traffic saved relative to the original geometric caps. At 32K this arm retains a 20,096/25,472 B K advantage over split. At 16K it loses by 592,256/179,456 B against split. At 64K it saves 347,904/414,592 B over the paired RULER-only frontier. These are six selected calls. Whole-workload p95 and device timing remain open. [Transfer receipt](ladder.json)

Post-issue accounting partitions already-paid compact blocks from the remaining upper-bounded region. It combines their row-count-weight products with the fine bounds and paid exact-key lower mass. Zero extra K and V bytes give an ordinary unopened mass ceiling of 33.1174% cold and 22.0145% at seal across the four heads. The dense verifier measured 1.9153% and 1.3068%. The tradeoff leaves more of the ordinary audit dependent on coarse bounds. [Ordinary mass receipt](ordinary64.json)

Can a compact subblock record shrink residual inflation enough at 16K to retain the 64K byte advantage?

## Reproduction

Run from the `k-native-key-buckets` worktree directory. Set `PACKET` to the path containing these files, `RAW` to the verified raw/smollm3 archive path, `CFG` to the matching config, `PY` to assertion-enabled Python 3.12 with NumPy 2.5.5 and `OUT` to a scratch output directory. Use one OpenBLAS, OMP and vecLib thread.

~~~sh
rtk proxy "$PY" -B "$PACKET/conditional_hull.py" "$PWD" "$RAW" "$CFG" "$OUT/final64.json" --lengths 65536
rtk proxy "$PY" -B "$PACKET/conditional_hull.py" "$PWD" "$RAW" "$CFG" "$OUT/ladder.json" --lengths 16384 32768 65536 --external ruler
rtk proxy "$PY" -B "$PACKET/check_conditional.py" "$PWD" "$CFG" "$OUT/boundary.json"
rtk proxy "$PY" -B "$PACKET/check_raw_ids.py" "$PWD" "$RAW" "$CFG" "$OUT/raw-id-equality.json"
rtk proxy "$PY" -B "$PACKET/ordinary_conditional.py" "$PWD" "$RAW" "$CFG" "$OUT/final64.json" "$OUT/ordinary64.json"
~~~

The retrospective block-demand screen is separate from the addressed receipt. Prepare its dense operands in a fresh scratch directory.

~~~sh
rtk proxy mkdir "$OUT/prepared"
rtk proxy "$PY" -B "$PACKET/prepare.py" "$PWD" "$RAW" "$CFG" "$OUT/prepared"
rtk proxy "$PY" -B "$PACKET/screen.py" "$PWD" "$RAW" "$CFG" "$OUT/screen.json" "$OUT/prepared"
~~~

The full replay source hash is `3105211f84cd7fe8f28a2f1fab25e925906768fdeeb4288ff11d0f5937776cd6`.
