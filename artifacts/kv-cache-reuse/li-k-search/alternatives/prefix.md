# Adaptive deterministic attention from exact signed prefix sums

The strongest finite reader in the monotone-order comparison buys score endpoints before choosing the value aggregates it needs. At 65,536 synthetic rows the four-head group reads **438,912 B** with a value checkpoint every 64 ranks, versus **752,000 B** for the count-and-energy summaries and **33,554,432 B** for dense K/V. Its resident index is **527,104 B**, including the rank permutation. The proof below gives a deterministic 0.039-weighted-RMS certificate for every passing head. The paid order gate and its structural limits are the same as in the main construction. [Inputs, normalization, order, finite precision and writer](README.md) · [Reader and writer](prefix_compare.py) · [Frozen evidence](prefix-receipt.json)

## Subdividing ranks using endpoint weights

Use the same nonnegative, maximum-shifted weights $w_i$ and put $p=\operatorname{bitlength}(n)+32$, $W_i=2^p w_i$, $D_W=\sum_i W_i$. In each certified descending rank interval $B$, buy its two endpoint keys through the rank map and evaluate their exact integer dots. The lower exponential routine returns a nonnegative integer less than or equal to its true tick weight, at distance at most two. Set $L_B$ equal to this lower approximation for the last rank. For the first rank add two to the lower approximation, capping at $2^p$, to obtain $H_B$. Then $L_B\le W_i\le H_B$ on the whole interval.

Assign every row in the interval the integer coefficient

$$
 c_B = \min(2L_B,\lfloor\sqrt{L_B H_B}\rfloor).
$$

If $L_B=0$, use $e_B=H_B$. Otherwise put

$$
 e_B=\max\left(
 \left\lceil\frac{(L_B-c_B)^2}{L_B}\right\rceil,\;
 \left\lceil\frac{(H_B-c_B)^2}{H_B}\right\rceil
 \right).
$$

The function $(z-c)^2/z=z-2c+c^2/z$ is convex on $z>0$. The endpoint computation therefore gives $(W_i-c_B)^2/W_i\le e_B$ for every row, including $L_B=0$, where $c_B=0$. The cap $c_B\le2L_B$ will bound output rounding even if a very small weight receives a substantial relative overestimate without this cap.

Maintain $U=\sum_B |B|H_B$, $A=\sum_B |B|c_B$, and $E=\sum_B |B|e_B$. For $A>0$, the exact rational candidate is $y=\sum_B c_B\sum_{i\in B}v_i/A$. Since $\sum_i W_i(v_i-o)=0$, weighted Cauchy–Schwarz gives

$$
 \|y-o\|
 \le A^{-1}\sqrt{\sum_i (W_i-c_{B(i)})^2/W_i}\,
                \sqrt{\sum_i W_i\|v_i-o\|^2}
 \le \frac{\sqrt{UE}}{A}\,M .
$$

This step is independent of the signs and relative norms of the original BF16 values. For $E_j=\sum_i W_i v_{ij}^2/D_W$, the domination $c_B\le2W_i$ also gives $|y_j|\le2^{133}(2U/A)E_j$ and $|y_j|^2\le(2U/A)E_j$. The candidate is a convex combination of finite BF16 values. Near zero use $\operatorname{dist}(y_j,\mathrm{FP32})^2\le2^{-150}|y_j|$ and in the normal range use the squared relative rounding bound $2^{-48}$. With $\kappa=2^{-17/2}$, the actual output $x=\operatorname{RN}_{32}(y)$ satisfies

$$
 \|x-o\|/M
 \le \frac{\sqrt{UE}}{A}+\kappa\sqrt{\frac{2U}{A}} .
$$

If $M=0$ all values vanish and every emitted word is zero. The reader tests this expression against $39/1000$ using integer comparisons. For $a=UE/A^2$, $b=U/(65536A)$, and $t=39/1000$, test $t^2-a-b\ge0$ and $(t^2-a-b)^2\ge4ab$. Only once this passes does the reader buy the required signed value-prefix checkpoints. Zero-coefficient intervals need no value purchases.

First try the whole chain of every root. If the global test fails, cover each descending order by dyadic rank intervals $[2^j,\min(2^{j+1}-1,m)]$. Pop a refinable interval with largest $|B|e_B$ from a heap and bisect its ranks. Replace its three totals by those of its children. Recheck after each split. Common score shifts and ties cause no ambiguity because every comparison uses the original integer dot. The reader can perform the same calculation for several heads on the same retained backing lines, selecting different partitions for each.

### Why the reader terminates in polylogarithmic query work

Let $\zeta=1/2048$. Freeze a rank interval of length $s$ starting at one-based rank $a$ as soon as $s-1\le\zeta a$. At most $O(\zeta^{-1})$ subintervals of one original dyadic rank block can be created by midrank bisection before all its descendants are frozen. In fact the original width is at most its starting rank, so after $\lceil\log_2(1/\zeta)\rceil$ bisections every descendant satisfies the condition, including the integer ceiling in the width. There are $O(\log(n+1))$ initial rank intervals in a root and at most $O(\log(n+1))$ roots.

For a descending sequence and any height with a true superlevel prefix of length $k$, the upper endpoint envelope extends it by at most $\zeta k$ on a completely frozen partition. The lower endpoint envelope shortens it by at most $\zeta k$. If the boundary is between intervals both envelopes have the true count. If it lies strictly inside a block starting at $a$, either discrepancy is at most $s-1\le\zeta a\le\zeta k$. An empty superlevel prefix remains empty. Integrating over heights yields

$$
 \sum_B |B| W_{\rm first(B)}\le(1+\zeta)D_W,\qquad
 \sum_B |B| W_{\rm last(B)}\ge(1-\zeta)D_W .
$$

For $L=L_B$ and $H=H_B$, $L\le c_B\le H$ and $c_B\le2L$. Thus $(c_B-L)^2/L\le c_B-L\le H-L$ when $L>0$, and $(H-c_B)^2/H\le H-c_B\le H-L$. Since $H-L$ is an integer, rounding up either endpoint bound preserves $e_B\le H-L$. The same inequality holds when $L=0$. Consequently on a completely frozen partition

$$
 \frac{U}{D_W}\le 1+\zeta+2\gamma,\qquad
 \frac{A}{D_W}\ge 1-\zeta-2\gamma,\qquad
 \frac{E}{D_W}\le 2\zeta+4\gamma,\qquad
 \gamma=n/D_W<2^{-32}.
$$

Here a true maximum of weight one exists, so $D_W\ge2^p$. Substitution into the numerical certificate gives less than 0.036, already inside the 0.039 target. The heap cannot empty without a passing partition. This proof supplies a uniform complexity cap for all passing inputs. No relationship between raw value norms is needed.

A source interval sum is the difference of two exact prefix vectors in the ascending physical rank order. For checkpoint spacing $g$, the writer stores the cumulative vector at each multiple of $g$ and the end of the root. Rank zero has a known zero vector. The reader reconstructs a missing prefix by buying its nearest checkpoint, with at most $\lceil g/2\rceil$ original values and corresponding row IDs. One orientation suffices for both query signs. The stored integers use the exact common BF16 lattice of the root, with safely sized signed per-coordinate fields. The general per-coordinate integer needs at most $O(261+\log(n+1))$ bits. Its width header can use a self-delimiting encoding for arbitrary $n$. The finite implementation stores the per-coordinate widths as bytes and acquires the width header only when a checkpoint is needed.

The native code charges both source payloads and all index lines, including repeated rank selections when they fall on different lines. At fixed tolerance, $g$ and 128 dimensions, query work and backing reads are polynomial in $b+\log(n+1)$ on every passing input. More explicitly there are $O(\zeta^{-1}\log^2(n+1))$ rank intervals over the prefix and $O(g)$ additional selected source rows per completed interval. Choosing $g$ polylogarithmic still gives polylogarithmic queries. The index is the slope/directory data, rank-to-original mapping, and $O((n/g+\log(n+1))d(261+\log(n+1)))$ bits of signed checkpoint payload, in addition to the retained original source. Variable-width original keys require storing their actual byte offsets as well as the row IDs. Through the binary forest, each original row contributes to at most $1+\lfloor\log_2 n\rfloor$ deterministic sealing passes. Each pass includes sorting, exact prefix arithmetic and writes. Large carries can read and rebuild the whole prefix. The frozen large-size writer measurements are for the displayed prefix seal.

## A score-band comparator

A second reader uses the same signed checkpoints and purchases galloping/binary searches in the descending rank order. Starting from the first remaining rank, group the longest contiguous interval whose score differs from that first score by at most $1/15$. The actual integer stride is $\lfloor\sqrt{128\,2^{532}}\rfloor$ divided by 15 with integer floor. In physical units it is at most $1/15$. The reader tests the last key before galloping, so a nearly uniform root needs only endpoint keys and a single value sum. A group gets its last lower coefficient. Stop on a tail if its count times its first purchased upper tick is at most $2^{-24}$ times that root's already accumulated lower mass, or if the upper tick is at most two. The absolute tiny-tail test ensures the number of score bands is $O(\log(n+1))$ even in a root whose every weight lies far below the global maximum.

For a retained row, the exact endpoint weight is between $(1-\rho)w_i$ and $w_i$ for $\rho=1/15$, because $1-e^{-1/15}<1/15$. To account for discarded tails, first give them the temporary weight $(1-\rho)w_i$ too. All these temporary weights $s_i$ satisfy $|s_i-(1-\rho/2)w_i|\le\rho w_i/2$. Removing the temporary tails and lowering the retained endpoint weights to grid ticks costs at most $\epsilon D$ with $\epsilon=2^{-24}+2^{-30}$. The relative tail test is paid against accumulated lower mass, and each of the absolute tiny-tail and retained rounding losses sums to at most $2n2^{-p}$. The additional loss is nonnegative and dominated rowwise by $w_i$. Centered Cauchy–Schwarz using $\sum_iw_i(v_i-o)=0$ gives $\|y-o\|/M\le(\rho/2+\sqrt\epsilon)/(1-\rho-\epsilon)$. For this lower-weight candidate the final rounding term is at most $\kappa/\sqrt{1-\rho-\epsilon}$. The total is below 0.039. This gives the score-band comparator the same tolerance on the actual emitted words.

## Paid comparison

All readers use the same synthetic native BF16 rows, supplied four queries, original KV-head sharing, 128 B line size and exact dense reference. Source and index files are cold at call entry. Rows bought by one head can serve a later head during the same call. Every value-prefix checkpoint spacing gives the exact same output words for a fixed algorithm. The independent directed dense checks cover all four heads and three sizes for each deterministic prefix algorithm. Additional packed controls exercise zero RMS, opposite FP32 subnormal outputs, cancellation of the two largest-magnitude finite BF16 values, a 705-bit query, a rank-localized rare value immediately before a score cliff, and the dense branch after a failed gate. Their largest error upper bound is 0.007497 times the dense weighted RMS. The 4,096-row diffuse heads close a whole root after two endpoint keys. The adaptive 65,536-row outputs use 48–87 rank intervals per head. [All three spacings, both comparator methods and per-head bills](prefix-receipt.json)

| Rows | Adaptive prefix reads, $g=1$ | Index, $g=1$ | Adaptive reads, $g=64$ | Index, $g=64$ | Score-band reads, $g=1$ | Fixed rank/energy reads | Dense reads |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 95,232 B | 611,072 B | 117,248 B | 26,368 B | 371,200 B | 476,288 B | 2,097,152 B |
| 16,384 | 162,432 B | 3,785,472 B | 261,632 B | 123,904 B | 1,663,744 B | 615,296 B | 8,388,608 B |
| 65,536 | 238,976 B | 17,171,200 B | 438,912 B | 527,104 B | 2,542,208 B | 752,000 B | 33,554,432 B |

The fixed count/energy construction returns from mean summaries with zero original K/V purchases. The adaptive prefix construction buys original keys and can buy individual values to reconstruct sparse checkpoints. On this panel the latter costs fewer total bytes across all four heads, even with spacing 64 and its smaller index. The score-band variant beats fixed summaries for the 4,096-row group and loses on the two larger groups. A dense-source query outside the cone still pays for the failed gate. All these comparisons measure address-level backing traffic, and the synthetic queries deliberately select the tested orders. They do not measure incidence of such order on a captured decoder, serving latency, or optimality over all monotone-order algorithms.
