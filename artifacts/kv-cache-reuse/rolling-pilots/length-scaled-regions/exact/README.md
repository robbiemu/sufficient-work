# Exact regional marks on a length-scaled grid

One packed BF16 reader uses an append-maintained box forest, original K/V at selected addresses, shared exact marks, and a directed check of the actual FP32 output. On four nested BF16 prefixes its key traffic stays below 0.61 MB and every head stops at level 2. The same executable completes all twelve native SmolLM3 PG-19 sealed states with dense replacement under both tested threshold policies. [Structured measurements](synthetic.json) · [Native four-seal ladder](native.json)

| Sealed rows | Paid K | Paid V | Largest directed FP32 ceiling | Largest original RMS error observed | Ordinary unopened upper, worst head |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,192 | 565,120 B | 281,088 B | 4.2200% | 0.6351% | 75.9670% |
| 16,384 | 572,800 B | 287,232 B | 4.1522% | 0.5132% | 88.1082% |
| 32,768 | 566,656 B | 262,656 B | 4.1877% | 0.5891% | 94.3322% |
| 65,536 | 605,184 B | 260,608 B | 4.0852% | 1.0926% | 97.1465% |

The bounds apply to each fixed four-head call with 5% total failure probability under independent ideal bits. The seeded experiment gives a finite instance of the law. The observer recomputes the original values, exact BF16 dots, ordinary mass and reached sample memberships after issuance. The code models serialized persistent lines with query-local retention. The byte model covers cache backing transfers. Host archive I/O and device time have separate costs.

## Writer and reader

A 640-byte record contains two exact BF16 extrema vectors and binary64 bounds on unweighted energy, centered energy and centered norm radius. The center is the first stored BF16 value. Each 128-row append publishes a leaf, then carries aligned sibling aggregates in append order. A region ending at one-based page $e$ at height $h$ has byte offset $640[2(e-1)-\operatorname{popcount}(e-1)+h]$. The reader pays for the directory, center and addressed records. It derives the complete dyadic frontier from the committed count. Refinement buys both child records and intersects their score intervals with the parent. The reader determines the bounded number of refinements before marks. Address validation uses the original snapshot boundary. The existing lossless exponent and mantissa backing bills addressed original K. The raw V reader bills exact retained or sampled rows. [Append writer](forest.py) · [Query and ledger](reader.py)

The count policy picks a finite paid upper logit $C_h$ over regions and exact rows. All weights $w_{hi}=\exp(s_{hi}-C_h)$ are at most one. The grid starts at eight times a power-of-two length threshold and halves three times. The suffix policy shifts by a lower score endpoint of its paid best row from row zero and the suffix. Its four levels come from the paid lower mass and shrink by factors of eight. The same code allows weights above one. Retained rows contribute exact weights, while untouched pool rows use Li's shared-mark PPS law $U_i\le w_{hi}/\tau_h$. Heavy pool rows contribute deterministic HT coefficient $w_{hi}$. This grid changes the effective canonical thresholds. Softmax output and original weighted RMS are invariant under its common score shift. [Li Appendix F.3](https://arxiv.org/html/2610.24991v1#A6.SS3)

A region with paid weight cap $b_{h,R}$ uses the shared dyadic cutoff that rounds up $\max_h b_{h,R}/\tau_h$, clipped at one. The region excludes marks above the cutoff before a key prefix or word. When a cutoff rises from $s$ to $t$, the remaining rows get geometric proposals at rate $(t-s)/(1-s)$. Select against the sparse sorted seen IDs and assign each new row a shared mark on $(s,t)$. Retain its bits across heads and levels. This construction realizes the same independent ideal row-mark law. Directed survival powers enclose rational gap probabilities. Ambiguous comparisons refine the same bit stream against the exact BF16 dot. [Mark generation](marks.py)

## Checking the emitted word

Fix a head and a predeclared level. Let $D,N,E$ denote original mass, numerator and weighted squared value norm. The paid HT estimator has $\widehat D,\widehat N$. With fixed center $c$, set $Z=(\widehat N-N)-c(\widehat D-D)$. Valid variance proxies are

$$
\operatorname{Var}(\widehat D-D)\le \tau_h\sum_R b_{h,R}|R\setminus A|,
\qquad
\mathbb E\|Z\|^2\le \tau_h\sum_R b_{h,R}\sum_{i\in R}\|v_i-c\|^2 .
$$

Here $A$ is the retained set. A light row has variance $\tau_h w_i-w_i^2$ in its HT coefficient. A heavy or retained row has zero variance. The scalar and centered vector increments are bounded by $\tau_h$ and $\tau_h\max_R r_R$. Two-sided scalar and Hilbert Bennett bounds each pay probability $2e^{-L}$ at $L\ge\log(4HJ/\delta)$ for $H$ heads and $J$ stages. Their radii $r_D,r_Z$ can also use the directed Bernstein upper $\sqrt{2\sigma^2L}+(2/3)ML$ with variance proxy $\sigma^2$ and increment bound $M$. Union over the fixed grid covers all earned stops. When the optional statistical mass interval and deterministic interval are disjoint, the deterministic bought bounds supply the gate. An exact-zero centered radius contributes zero. Arithmetic failure in the optional tighter Bennett check uses the directed Bernstein radius. [Pinelis, Theorem 3.4](https://arxiv.org/abs/1208.2200)

The original $D$ and $E$ floors use the bought rows and directed regional lower weights. The gate subtracts an upper on row zero's energy from its regional energy before adding its exact weighted term. For the actual emitted word $x$, the direct lane bounds $\|\widehat N-\widehat D x\|+r_Z+r_D\|x-c\|$ and divides by $\sqrt{D^- E^-}$. The second lane bounds the exact sampled ratio $z$ and its difference from the binary64 proposal $z'$ that is then rounded to FP32. If $\gamma$ bounds $\|z-o\|/\mathrm{RMS}$ and $\eta$ bounds $\|z'-z\|/\mathrm{RMS}$, the emitted word has error at most $2(\gamma+\eta)+2^{-17/2}$. The last term covers nearest-FP32 rounding of the original mean with BF16 values, even at subnormal ties. The product rounding grid and triangle inequality give the factor of two. This lane avoids amplifying word rounding by an unusually large realized HT denominator. [Rounding proof and sharp boundary](../reference/proof.md)

## Work in the growing regime

Use fixed finite BF16 score operands, fixed head count and width, a bounded suffix, and a uniformly positive paid lower weight $a$ under count scaling. Require published unweighted value energy per pool row above $e>0$, a uniform bound $R$ on centered pool and suffix norms, and a verified uniform enclosure margin for the sampled ratio. These conditions permit varying signed keys and values. They constrain the quality of the paid box, the original values, and the arithmetic.

For a sufficiently large constant target $T$, the last threshold lies between $m/(2T)$ and $m/T$ for all large sealed lengths. The deterministic denominator $\sqrt{D^-E^-}$ is bounded below by $am\sqrt e$ up to strict finite margins. The variance proxies are $O(\tau m)$. The final normalized sampled-ratio radius is bounded, with the same margins, by

$$
 \gamma \le
 \frac{2R}{a\sqrt e}
 \left(\sqrt{\frac{2L}{T}}+\frac{2L}{3T}\right).
$$

The sampled ratio is a convex combination of paid values even on a rare tape. Fixed $T$ with strict slack funds the final FP32 lane for every reached sample on the stated class. The finite 1,536-target replay records attained earlier stops. The asymptotic argument uses adequate blocked arithmetic to preserve the stated strict margins.

Because the paid upper weights are at most one and the last threshold is a power of two, the dyadic upper rate is below or equal to $2/\tau$. The sum of expected final exposures is at most $4T$. A Chernoff bound for independent Bernoulli exposures gives $P(X>A)\le(m+1)^{-3}$ with an upper mean $\mu$ and $A=\lceil\max(4\mu,8\log(m+1))\rceil$. Fund setup, the bounded suffix and paid reference, and five 128-byte backing lines per allowed original proposal. The dense branch then costs $O(m)$ with an expected contribution $o(1)$ under the stipulated input and arithmetic conditions. The complete query has $O(\log m)$ expected paid records and $O(1)$ expected original row reads. Growing addresses and random-bit work add polylogarithmic factors. The executable supports finite addresses and reduction widths. The mathematical extension needs wider addresses and adequate reductions, and keeps the BF16 key, query and value fields.

Exact recovery leaves zero missed sampled HT mass and count at each reached level. Ordinary mass uses the bought region bounds for the unopened counts and a lower sum over bought exact keys. In the tested structured class the ordinary unopened fraction tends toward one. A fixed numerical Li grid or a small fixed ordinary omission target would force linearly many original acquisitions in this regime. The native count-scaled calls exhaust the output grid. The native suffix-scaled calls cross the proposal budget before drawing marks. The matched split lifecycle is cheaper in both tests. [Native replay](native.json) · [Native grant control](../native-grants/README.md)

## Reproduce

Use assertion-enabled Python 3.12.10 and NumPy 2.5.5. Set REPO to the evidence checkout, RAW to the authenticated capture directory, PACK to this directory, OUT to scratch and PY to the pinned interpreter.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PY" -B "$PACK/replay.py" "$REPO" "$RAW" "$OUT/synthetic.json" --mode synthetic
rtk proxy "$PY" -B "$PACK/replay.py" "$REPO" "$RAW" "$OUT/native.json" --mode native
rtk proxy cmp "$OUT/synthetic.json" "$PACK/synthetic.json"
rtk proxy cmp "$OUT/native.json" "$PACK/native.json"
~~~
