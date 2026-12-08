# Certified value refinement for growing KV caches

A decoder can inspect every key while leaving some value-refinement records unread. We give a deterministic reader that chooses one value mode per tile for all query heads sharing it. At seal time the writer summarizes the errors of its coarse and complete value codes. At query time the reader starts with an exact suffix and spends the error allowance of the rows it has already visited. A final check certifies the actual emitted vector against dense attention on the same original operands. Both the mixed reader and its complete-code recovery may decline to emit. On a frozen three-model panel, the mixed reader certified 179,520 head outputs and reduced charged traffic by 5.78% against the cheapest of three complete encodings per tile. A matched Metal implementation at one 64K model endpoint subsequently failed to give a consistent latency gain. [Three-model replay](../artifacts/kv-cache-reuse/rolling-generalization/README.md) · [Device measurements](../artifacts/kv-cache-reuse/rolling-pilots/device/README.md)

## 1. Target and access model

At one causal attention call, fix a nonempty sequence of visible pairs $(k_i,v_i)$ and a nonempty group of query heads. Each head has its own $q$ and shares the same pairs. Inputs denote the exact real values of their finite stored BF16 coordinates, including the model's prescribed transformations of queries and keys. For one head of width $d>0$, take any common finite shift $a$, put $w_i=\exp(q^\top k_i/\sqrt d-a)>0$, and define

$$
Z=\sum_i w_i,\qquad N=\sum_i w_i v_i,\qquad Q=\sum_i w_i\|v_i\|_2^2,\qquad y=N/Z.
$$

The requested guarantee is $\|x-y\|_2\le \tau\sqrt{Q/Z}$. The original values determine this weighted RMS even when the dense output cancels. Since $Z>0$, the equivalent residual test is $\|N-Zx\|_2\le\tau\sqrt{ZQ}$. Both statements are invariant under a common score shift. If $Q=0$, positivity of every weight forces every $v_i=0$ and the requested output is zero. The theorem allows $0\le\eta<1$ and $\tau\ge0$. The frozen policy uses nominal allowances $\eta=49/1000$ for coding and $\tau=1/20$ for output. [Growing-cache question K](../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Parent question R](../investigation/R.md)

The writer may inspect original rows when they arrive and when it seals them. The reader gets the query, exact suffix, directories and the published tile records. The original sealed values are mathematical reference data. On the ordinary path the reader acquires one tile's losslessly represented keys and metadata, reads its value prefix, and reads its refinement only if selected. Earlier tile summaries depend only on their own source rows. The group makes its decision using the current query and the visible history. [One-tile implementation](../artifacts/kv-cache-reuse/cross-layer-rolling/compact/program/rolling_replay.py) · [Codec](../artifacts/kv-cache-reuse/cross-layer-rolling/compact/program/split_values.py)

**Theorem 1 (rolling reader).** Suppose the writer publishes the state and bounds of §§2–3 for each completed tile. Suppose each accepted numerical operation provides the enclosures specified in §§3–5 for its actual decoded inputs, and the chosen output format has a finite representation for any vector it returns. For every finite sequence of appends and completed seals, the reader of §§4–5 returns either a group of certified vectors or `Unavailable`. In the first case it supplies, for every head, a nonnegative bound $U\le\tau$ with

$$
\|x-y\|_2\le U\sqrt{Q/Z}.
$$

Only a unanimous coarse decision can omit a nonempty refinement. In the second case the reader emits no certified vector. Bounds and traffic are conditional on the published representation and the stated arithmetic. The theorem requires neither a distribution on queries nor knowledge of future rows.

## 2. Append, seal and reconstruct

Let $B>0$ be the tile size and $s>0$ the protected suffix length. At length $n$, put $p=\lfloor\max(0,n-s)/B\rfloor$. Tile $j<p$ represents exactly rows $[jB,(j+1)B)$ in order. The exact suffix represents $[pB,n)$. The implementation uses $B=d=128$, $s=64$. Whenever $n\ge s$, the suffix contains $s$ through $s+B-1$ rows.

**Lemma 2 (state invariant).** The empty state is valid. Append each new pair to the suffix. When its length reaches $s+B$, seal its oldest $B$ rows, publish one complete tile and its directory entries, and retain the remaining $s$ rows. Each completed transition preserves the partition and the association of every key, value and seal certificate with its original row.

*Proof.* Before a seal, appending extends only the right endpoint of the suffix. At a seal that suffix is exactly $[pB,pB+B+s)$. Moving $[pB,(p+1)B)$ into the next tile leaves $[(p+1)B,n)$ in the suffix. The old tiles keep their indices and contents. Induction gives the assertion, including across repeated seals. Cold construction chunks a supplied prefix at the same boundaries. A call observes one published state. This is a logical invariant for completed publication. [Append and directory ledger](../artifacts/kv-cache-reuse/growing-layer13/growing_wire.py) · [Physical writer](../artifacts/kv-cache-reuse/rolling-pilots/device/packed.py)

At seal time write $f_i$ for the complete reconstruction and $c_i$ for the coarse prefix reconstruction. The writer tries four-, six- and eight-bit signed integer codes with one binary32 scale per coded row. It chooses the first width whose upward error norm is at most a downward estimate of $\eta\|v_i\|$. If all fail, it stores the BF16 words. The zero row decodes to zero. Thus every row satisfies $\|v_i-f_i\|\le\eta\|v_i\|$. The prefix stores verbatim rows or the scale, sign and top three magnitude bits. A refinement supplies the remaining zero, two or four bits. Writing a magnitude as $m=2^r h+\ell$ with $0\le\ell<2^r$, the complete decode recovers $m$ and the coarse decode uses $2^r h+(2^r-1)/2$. Integer zero receives the positive sign. Multiplication of these small integers or half-integers by the stored binary32 scale is exact in binary64. Lossless framing preserves each decoded word. [Row acceptance](../artifacts/kv-cache-reuse/greedy_baselines.py) · [Scale and integer encoder](../scripts/replay_kv_coded_value_scan.py) · [Wire round trips](../artifacts/kv-cache-reuse/cross-layer-rolling/check_split_wire.py)

## 3. What a sealed tile certifies

For each nonempty tile $R$ the writer retains the following bounds. They refer to the values decoded from its actual published records. Norms are Euclidean, with the induced operator norm for matrices.

| Stored quantity | Required inequality |
| --- | --- |
| Per-row lower energy $e_i$ | $0\le e_i\le\lVert v_i\rVert^2$ |
| Per-row complete residual $r_i$ | $\lVert v_i-f_i\rVert\le r_i$ |
| Center $m$ and radius $\gamma$ | $\lVert\mu-m\rVert\le\gamma$, where $E_i=v_i-c_i$ and $\mu=B^{-1}\sum_{i\in R}E_i$ |
| Spectral-norm bound $\sigma$ | $\lVert C\rVert_{2\to2}\le\sigma$, where $C$ has rows $E_i-\mu$ |

The coarse mode represents $c_i+m$ and the complete mode represents $f_i$. The center corrects the average **error** of the coarse code. The exact suffix represents $v_i$ itself.

**Lemma 3 (constructing the spectral witness).** Enclose the exact mean coordinatewise around a computed mean $\widetilde\mu$ with radii $b_j$. For the stored center $m$, an upward bound on $\|(|\widetilde\mu_j-m_j|+b_j)_j\|_2$ is a valid $\gamma$. Let $A$ be a computed centered matrix with $|C_{ij}-A_{ij}|\le D_{ij}$. Given entrywise upper bounds $g_{jk}\ge |(A^\top A)_{jk}|$, put $L=\max_j\sum_k g_{jk}$. Then an upward bound on $\sqrt L+\|D\|_F$ is a valid $\sigma$.

*Proof.* The first claim follows coordinatewise by the triangle inequality. Put $G=A^\top A$. By symmetry and $2|u_j u_k|\le u_j^2+u_k^2$, we have $u^\top Gu\le\sum_j u_j^2\sum_k |G_{jk}|\le L\|u\|^2$. Thus $\|A\|_{2\to2}\le\sqrt L$. Rowwise Cauchy–Schwarz gives $\|(C-A)u\|^2\le\|D\|_F^2\|u\|^2$, proving the second claim. The writer encloses the rounded subtractions $v_i-c_i$, their coordinate sums and the subtractions used to center them. It bounds the dot products in the Gram matrix using absolute product sums, taking the greatest absolute interval endpoint before adding a row. These are all seal-time operations. [Writer arithmetic](../artifacts/kv-cache-reuse/cross-layer-rolling/compact/program/split_values.py) · [Independent rational checks](../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md)

For one head let $0\le l_i\le w_i\le u_i$, and write $Z_R,Q_R$ for the exact mass and weighted original energy on $R$. For any finite scalar $b$, put $d_i=\max(|l_i-b|,|u_i-b|)$.

**Lemma 4 (coarse and complete caps).** The following bounds need only the retained fields and current weight endpoints.

$$
\begin{aligned}
\left\|\sum_{i\in R}w_i(v_i-c_i-m)\right\| &\le (\textstyle\sum_i u_i)\gamma +\sigma\|(d_i)_{i\in R}\|_2,\\
\left\|\sum_{i\in R}w_i(v_i-f_i)\right\| &\le \textstyle\sum_i u_i r_i,\\
Z_R&\ge\textstyle\sum_i l_i,\qquad Q_R\ge\textstyle\sum_i l_i e_i.
\end{aligned}
$$

*Proof.* The first error vector is $Z_R(\mu-m)+C^\top(w_R-b\mathbf1)$ because the centered rows sum to zero. Use $\|C^\top\|=\|C\|$ and $|w_i-b|\le d_i$. The reader chooses the computed mean of the lower weight endpoints for $b$. Even a rounded mean is a valid common scalar. The complete cap is the triangle inequality term by term. Nonnegativity gives the two lower bounds. In exact arithmetic the writer's row contract also yields

$$
\sum_{i\in R}w_i\|v_i-f_i\|\le\eta\sum_i w_i\|v_i\|\le\eta\sqrt{Z_R Q_R}
$$

by Cauchy–Schwarz on $\sqrt{w_i}$ and $\sqrt{w_i}\|v_i\|$. Rounding the stored $r_i$ upward or $e_i$ downward can widen the comparison. [Existing centered-page inequalities](../lean/KVReads/AttentionRefinement/PageResidual.lean)

## 4. Spend the allowance on the processed rows

Start each head's accumulated value-error cap $A$ at zero and its lower mass and energy at the bounds computed from the exact suffix. Use the largest upper score endpoint on that suffix as a fixed shift for this head throughout the mixed attempt. Visit sealed tiles $p-1,\ldots,0$. At a tile add its lower mass and energy to the running lower bounds, rounding down to nonnegative $Z^-,Q^-$. Let $C_R^+,F_R^+$ bound the two errors in Lemma 4 from above. Compute the proposed cap $A_C$ by adding $A+C_R^+$ outward. Omit the refinement precisely when it is nonempty and every sharing head satisfies

$$
A_C\le \operatorname{lower}\!\left(\eta\sqrt{Z^-Q^-}\right).
$$

Set $A=A_C$ on this branch. Otherwise read the complete code and replace $A$ by an upper bound on $A+F_R^+$. For either choice accumulate the lower-endpoint weighted reconstructed vectors and continue. A nonfinite or unusable computation can route to recovery. [Frozen policy and implementation](../artifacts/kv-cache-reuse/rolling-generalization/replay.py) · [One-tile decision](../artifacts/kv-cache-reuse/cross-layer-rolling/compact/program/rolling_replay.py)

**Lemma 5 (rolling induction).** After each tile, the absolute norm of the accumulated original-minus-selected value numerator is at most the maintained $A$ for each head. In ideal exact arithmetic, using the exact mass, energy and the rowwise cap $\sum w_i\|v_i-f_i\|$ for a complete tile, the same reader maintains $A\le\eta\sqrt{Z_P Q_P}$ for every processed set $P$.

*Proof.* The suffix has zero value error. Each mode supplies a bound on the added error by Lemma 4, so the triangle inequality proves the first invariant even if the complete branch exceeds the current numerical allowance. A unanimous coarse choice directly establishes the second invariant in exact arithmetic. For a complete choice combine the previous budget with the exact complete cap and use

$$
\sqrt{Z_P Q_P}+\sqrt{Z_R Q_R}\le\sqrt{(Z_P+Z_R)(Q_P+Q_R)}.
$$

This is Cauchy–Schwarz on $(\sqrt{Z_P},\sqrt{Z_R})$ and $(\sqrt{Q_P},\sqrt{Q_R})$. Induction proves the claim. A complete choice made for one sharing head gives valid bounds for every other head. Lemma 2 makes the processed sets disjoint and exhaustive at the end. The final numerical gate uses the first invariant. It can reject even when exact arithmetic would have enough budget.

## 5. Certify the vector actually emitted

**Lemma 6 (emitted-vector bound).** Let $t_i$ be the selected reconstruction on every visible row. Partition the rows into the suffix and the visited tiles. For every such block $R$ take $V_R\ge\max_{i\in R}\|t_i\|$. Let $A$ be the final value-error cap. Let $\widehat N,\widehat Z$ be the machine numerator and denominator used to propose the actual output words $x$. The numerical checker supplies nonnegative bounds

$$
\begin{aligned}
W&\ge\sum_R V_R\sum_{i\in R}(u_i-l_i), & J&\ge\left\|\widehat N-\sum_i l_i t_i\right\|,\\
H&\ge\|\widehat N-\widehat Zx\|, & D&\ge\max(\widehat Z-Z^-,Z^+-\widehat Z),
\end{aligned}
$$

where $Z^-\le Z\le Z^+$. Let $S^->0$ be a lower bound on $\sqrt{ZQ}$ from the nonnegative lower mass and energy. An outward upper bound $U$ on $(A+W+J+H+D\|x\|)/S^-$ certifies $\|x-y\|\le U\sqrt{Q/Z}$.

*Proof.* Add the following five vectors in order. Their intermediate terms cancel exactly.

$$
N-Zx=\sum_i w_i(v_i-t_i)+\sum_i(w_i-l_i)t_i
 +\left(\sum_i l_i t_i-\widehat N\right)
 +(\widehat N-\widehat Z x)+(\widehat Z-Z)x.
$$

Lemma 5 bounds the first norm by $A$. The second norm is at most $W$ since $0\le w_i-l_i\le u_i-l_i$. The last three norms are at most $J,H,D\|x\|$. Apply the triangle inequality, use $S^-\le\sqrt{ZQ}$ and divide by $Z>0$. This argument accepts a proposed vector of any precision, provided $H$ uses the words that will be returned.

All numeric premises have a retained-data construction. Enclose scores from the read keys and the shift, exponentiate the endpoints outward, sum lower endpoints for $Z^-$, and sum upper endpoints for $Z^+$. Multiply lower weights by nonnegative lower row energies for $Q^-$. One direct construction of $J$ outwardly encloses each coordinate of $\sum_i l_i t_i$ and bounds its distance from $\widehat N$ by the norm of the coordinatewise maximum endpoint deviations. For $H$ enclose each coordinate of the product $\widehat Zx$ and subtract it from $\widehat N$ outward. No original sealed values enter either check.

The archived CPU reader uses a faster absolute summand bound for $J$. It accumulates a magnitude bound using upper block masses times row-norm caps. For a separately computed coarse dot and center correction it uses a cap at least $\max_i\|c_i\|+\|m\|$, so cancellation between those terms cannot underprice rounding. It applies its binary64 reduction slack, a subnormal allowance and outward additions, and separately encloses the quotient residual $H$. Its score and exponential routines use bounded reduction lengths, directed IEEE operations, and a table and Taylor remainder. A backend using different arithmetic needs valid enclosures for its own operations. The proof uses these enclosure contracts. The archived checks give numerical and wire evidence for the CPU backend. [Interval primitives](../scripts/kv_cert_intervals.py) · [Quotient residual](../scripts/replay_kv_decoder_certificates.py) · [CPU arithmetic audit](../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md)

**Lemma 7 (complete-code recovery).** Write $N_f=\sum_i w_i f_i$ and $Q_f=\sum_i w_i\|f_i\|^2$, taking $f_i=v_i$ on the suffix. If the complete reader supplies $u\ge0$ with $\|N_f-Zx\|\le u\sqrt{ZQ_f}$, the original-output error of $x$ is at most $(\eta+(1+\eta)u)\sqrt{Q/Z}$.

*Proof.* The full row contract and Cauchy–Schwarz give $\|N-N_f\|\le\eta\sqrt{ZQ}$. Also $\|f_i\|\le(1+\eta)\|v_i\|$, hence $Q_f\le(1+\eta)^2Q$. Apply the triangle inequality to $N-N_f+N_f-Zx$ and divide by $Z$. If all complete values vanish, $(1-\eta)\|v_i\|\le\|f_i\|=0$ proves that all originals vanish and certifies $x=0$ with bound zero.

One way to obtain $u$ uses Lemma 6 with target $f$, energy $Q_f$ and zero value error. The archived complete stream can also try $x=0$ when this arithmetic bound is loose. If $S=\{i:f_i\ne0\}$ has mass $Z_S$, then $\|N_f\|\le\sum_{i\in S}w_i\|f_i\|\le\sqrt{Z_S Q_f}$. Thus any upward bound on $\sqrt{Z_S/Z}$ is a valid $u$ for the **zero** vector. The stream can use $\sum_{i\in S}u_i$ and positive $Z^-$ to compute it, capped at one before taking the square root. The selected vector and its bound travel together. [Complete stream and retries](../artifacts/kv-cache-reuse/projection/coded_value_stream.py)

*Proof of Theorem 1.* Use Lemma 2 for the current snapshot and Lemmas 3–5 for its selected representation. Accept the mixed result only when every head's finite upper bound from Lemma 6 passes. On an unusable interval or failed final gate, read the complete records and apply Lemma 7 to every head. When needed the complete stream rereads exact BF16 keys to form integer dot products, subtracts each head's maximum in the integer domain, and rebuilds outward weight intervals. The common change of shift preserves $y$ and $Q/Z$. This recovery too returns only if every head passes. With all prescribed attempts exhausted the result is `Unavailable`. Each scan visits finitely many tiles and recovery has finitely many attempts. This constructs the group result and proves its specification. [Retry control flow and per-attempt billing](../artifacts/kv-cache-reuse/rolling-generalization/replay.py) · [Retry witnesses](../artifacts/kv-cache-reuse/rolling-generalization/audit/retry-audit.json)

In the mathematical comparison, equality with $\tau$ passes. The code steps below the nearest binary64 `0.049` for row acceptance and the coarse gate, and uses its slightly larger nearest value for the complete transfer. It compares the final bound to the nearest binary64 `0.05`. For a positive result it rounds the final division (mixed path) or addition (complete path) to nearest and then takes its next larger binary64 value. If that outward value equals the machine threshold $t$, the exact last operation is at most the midpoint between $t$ and its predecessor. That midpoint is $1/20-1/1441151880758558720$. Thus even this endpoint certifies the exact $1/20$ requirement, with mathematical bound $\min(U,1/20)$. Every published mixed-panel bound was strictly below $1/20$.

## 6. Two heads sharing one refinement

Consider an exact-arithmetic example of Lemmas 4–6 with one value coordinate. The exact suffix has one value $1$ and weight $1$. A two-row tile has original and complete values $(1,-1)$ and coarse values $(7/8,-7/8)$. Its center and center radius are zero and its centered spectral-norm bound is $\sqrt2/8$. For weights $(3/4,1/4)$ use $b=1/2$. Their spread has norm $\sqrt2/4$, so the spectral cap is $1/16$. The tile and suffix each have mass and energy one. The tile alone exceeds its $0.049$ allowance. Including the suffix gives $0.098$, enough to omit this refinement. The mixed answer is $23/32$ and the dense answer is $3/4$. The error $1/32$ equals the certified cap divided by total mass, and the weighted RMS is one.

Now add a second head with the same suffix and tile weights $(31/32,1/32)$. Its cap is $15/128>0.098$. The group reads the refinement and both heads receive their complete contributions. The example uses supplied exact weights and a two-row code to isolate the gate. On an actual 128-row development tile from Qwen2.5 PG-19 book 30312, layer 0, group 0, offset 16, the largest of the six rolling spectral pressures was 0.04842. The rolling plain-row and centered-row maxima were 0.09463 and 0.09262, and the isolated spectral test also failed. The shared rolling spectral decision omitted a 6,400-byte refinement. [Native six-head trace](../artifacts/kv-cache-reuse/rolling-generalization/checks.json)

A separate 192-row BF16 example demonstrates terminal failure. Take width 128, query first coordinate $8$, first key coordinate $-128$ only at row zero, value first coordinate $2^{35}$ there and $1$ on each other row. Set every remaining coordinate to zero. The exceptional row's weight relative to each other row is $\exp(-1024/\sqrt{128})$. Its large value makes the complete reader's numerical margin too wide, even after exact-score recovery. The candidate and complete routes report `excess pressure` and return no vector. High-precision attention puts the rejected proposal's error below $10^{-6}$ on the original RMS scale. An unavailable certificate expresses an inconclusive check. [Executable counterexample](../artifacts/kv-cache-reuse/cross-layer-rolling/check_unavailable.py) · [Independent retry replay](../artifacts/kv-cache-reuse/rolling-generalization/audit/retry-audit.json)

## 7. When the bytes saved pay for the check

The transfer unit is a cold aligned 128-byte line. The offline replay batches both possible tile products in audit arrays. Its charged addresses model a one-tile reader without an off-chip scratch spool. Independent streaming checks reproduced masks, emitted vectors and query bills on named calls. Define $\operatorname{align}(a)=128\lceil a/128\rceil$. For the frozen spectral layout, each tile retains $128$ downward binary16 energies, $128$ upward binary16 row residuals, $128$ BF16 center coordinates and two upward binary64 radii. This totals **784 bytes per tile** before aligning the whole certificate stream. A reverse scan reuses its boundary line. The candidate retains every refinement in backing storage. Both readers use the same lossless exact key records, suffix, complete numerical value codes and 5% original-RMS target. For a tile let $P_j,S_j$ be the prefix and refinement transfer sizes. The complete comparator chooses, at seal time, the smallest of an interleaved complete record, two separately framed banks, and a joined record. Each alternative uses its cheaper aligned raw or level-1 Deflate framing. Write $F_j$ for the resulting complete transfer size. The tagged directory is sufficient to decode the chosen bytes. [Complete format audit](../artifacts/kv-cache-reuse/cross-layer-rolling/review/README.md) · [Frozen layout](../artifacts/kv-cache-reuse/rolling-generalization/replay.py)

**Corollary 8 (ordinary query traffic).** Let $M$ be the set of omitted refinements, $D_v$ the split value directory extent and $D_f$ the complete directory extent. The excess query bytes of rolling over complete are exactly

$$
(D_v-D_f)+\operatorname{align}(784p)+\sum_{j<p}(P_j+S_j-F_j)-\sum_{j\in M}S_j.
$$

*Proof.* The common exact-key bill and the two raw suffix payloads cancel. The candidate pays $D_v=\operatorname{align}(32+16(p+1))$ and the complete reader pays $D_f=\operatorname{align}(32+8(p+1))$. Summing read extents gives the formula. Lifetime accounting adds cold construction, raw pair appends, reached-seal source reads, data and directory writes, old directory and shared certificate-line reads, and any retry traffic. The archived ledger uses the new aligned directory extent to price the old directory read at a seal. Capacity includes both split banks. For a tile of BF16 sevens the exact complete code uses four bits at scale one. Its refinement is empty, so metadata can add traffic even though value error is zero. [Independent line ledger](../artifacts/kv-cache-reuse/rolling-generalization/verify_panel.py) · [Wire and retry audit](../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md)

Two 32K Qwen2.5 development histories supplied 728 group calls per policy for a six-way test of row, centered-row and spectral caps under local or rolling budgets. All three local policies omitted zero bytes of refinement. Spectral rolling omitted 514,047,232 B and saved 341,497,728 B net, another 46,901,376 B beyond plain rolling. The least costly certified policy was frozen before evaluating the holdout. [Ablation](../artifacts/kv-cache-reuse/rolling-generalization/README.md#development-ablation) · [Frozen plan](../artifacts/kv-cache-reuse/rolling-generalization/freeze.json)

The frozen panel contained 18 model–history runs on six PG-19 and RULER-derived source prompts at nominal 16K, 32K and 64K. Qwen2.5-1.5B-Instruct, Qwen3-0.6B and SmolLM3-3B share six, two and four heads per KV group, respectively. Each history supplied 384 consecutive model-generated positions on an exact-input trajectory. The comparison charged 22 selected queries per history, consisting of one cold call, three seals and 18 warm calls, plus every applicable append. It covered 552 model–history–layer combinations and 55,968 sampled group calls. The mixed reader certified all 179,520 sampled head outputs without a retry. Its largest directed bound was 4.900019% and its largest dense-audited error was 4.410013%. [Capture and operand scope](../artifacts/kv-cache-reuse/rolling-generalization/capture/README.md) · [Coverage check](../artifacts/kv-cache-reuse/rolling-generalization/verified-panel.json)

| Frozen comparison | Charged bytes |
| --- | ---: |
| Complete per-tile minimum | 661,703,852,288 |
| Spectral rolling | 623,467,880,960 |
| Net reduction | 38,235,971,328 (5.78%) |

Rolling saved bytes at all 396 sampled full-stack positions. In 271 of 276 model–context–layer cells it lowered the paired p95 in **both** workloads. These repeated calls share models and trajectories. The final visible length is nominal minus 64. The 64K Qwen runs extrapolate the configured positions. SmolLM3 supports that length. The RULER-derived prefix contains the needles and essay, with its retrieval question beyond the captured prefix. The corresponding quality observation concerns continuation operators on the supplied trajectories. [Held-out bills](../artifacts/kv-cache-reuse/rolling-generalization/holdout-summary.json) · [Paired cells](../artifacts/kv-cache-reuse/rolling-generalization/holdout-cells.json) · [Replay commands](../artifacts/kv-cache-reuse/rolling-generalization/reproduction.md)

The older static selective reader is a separate baseline with a spool and a different reconstruction. On its matched four-history 32K subset, rolling won 36 of 44 stack positions and the paired p95 change was **+18,570,880 B**. The full-panel saving above answers the comparison with the complete reader. [Static selective comparison](../artifacts/kv-cache-reuse/cross-layer-rolling/rolling-vs-static.json) · [External review](../records/8edd1f2f-0790-4dae-b589-cd189cd47736.md)

A matched M3 Max pilot on SmolLM3 64K, layer 17, group 0, measured 24 paired rounds through publication and acceptance of the emitted FP32 words. The median paired rolling increases were **447.11 ms cold, 5.75 ms warm and 0.35 ms at the final seal**. At the seal, skipping 509 refinements saved 1,694,464 packed bytes, while both paths still inflated 1,022 frames and staged 33,521,664 B of values. The pilot stopped before approximate-feedback generation. A fused implementation would need to establish its own latency, and feeding certified vectors back through layers and tokens remains an open generation-quality experiment. [Matched device pilot](../artifacts/kv-cache-reuse/rolling-pilots/device/README.md) · [Independent device review](../records/941091ee-8e82-4538-b4e3-4c06fd01161c.md)

## 8. Relation to prior work and formalization

ReadKV uses progressive key and value representations and allocates a fixed read budget. Its canonical translation to an attention-error guarantee needs the full-precision operands. *Retained-State Certificates* studies online value-precision refinement with per-row residual receipts. RefineKV studies query-directed cluster expansion and identifies mixed-state re-scoring as a follow-up. WitCert gives Lean-checked runtime witness bounds, including control of softmax perturbation, and evaluates gating with on-device and closed-loop measurements. The construction here combines the centered **value-code residual**, a shared rolling budget based on **original weighted energy**, and a matched serialized bill for a growing cache. [ReadKV, Appendix E.4](https://arxiv.org/html/2610.11245v1#A5.SS4) · [Retained-State Certificates](https://openreview.net/forum?id=ezYCsakKyn) · [RefineKV, §7](https://arxiv.org/html/2611.28171v1#S7) · [WitCert](https://arxiv.org/html/2607.28699v3)

This result gives an instance of K and R with charged reads and a per-call certificate. Every visible key is scored, so key work grows at least linearly with the number of visible rows in this reader. Li asks for sublinear candidate generation with a guarantee about missed mass. The expected omitted Horvitz–Thompson mass in Li's Proposition 2 controls denominator bias. A high-probability certificate also needs a recall guarantee and an interval that accounts for the missed count. The ability to omit value bits with a paid exact-key scan supplies no such index. A separate native key-index screen and a subsequent two-endpoint projection pilot reproduced sampling decisions but exceeded the paid key baselines. [Li, §7 and Appendix A.9](https://arxiv.org/html/2610.24991v1#S7) · [Index assessment](../artifacts/kv-cache-reuse/rolling-generalization/assessment.md) · [Projection pilot](../artifacts/kv-cache-reuse/rolling-pilots/README.md)

The mathematical correspondence below distinguishes library facts already available at the evidence revision from the additional obligations of this proof. The existing guard uses a maximum-value-norm scale. Its output identities and centered-page results also apply with the new weighted-RMS normalization.

| Step | Correspondence for a Lean development |
| --- | --- |
| §2 | A finite append/seal state transition and its row-partition invariant. |
| §3 | Translate `PageWitness` by taking its residual to be $v_i-c_i-m$. Its true mean is $\mu-m$ and its centered rows are $C$. Reuse `pageResidual_le_interval`, `pageResidual_le_rows` and `rayleighUpper_of_rowSums` for Lemmas 3–4. |
| §4 | Fold over reversed tiles with a single Boolean conjunction over the finite group. Induct on the fold for the accumulated cap and the ideal budget. |
| §5 | Use `mass`, `numerator`, `denseOutput` and the residual identity. Add the weighted-energy denominator, emitted-word bound, complete transfer and zero-signal lemma. The success branch of the group reader quantifies over every head. |
| §7 | Subtract the two ordinary-query byte ledgers with the same key and suffix charges. |

The numerical interface comprises the retained inequalities, directed weight and energy endpoints, and the arithmetic residual bounds for the supplied emitted words. The native codec, Python/Metal floating-point implementation, timing and empirical traffic are connected by separate replay evidence. [Existing attention-refinement declarations](../lean/KVReads/AttentionRefinement/README.md) · [Gram enclosure](../lean/KVReads/AttentionRefinement/SpectralEnclosure.lean) · [Formalization guide](../docs/lean-formalization.md)
