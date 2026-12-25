# Reusing a ranked candidate tail at the strict zero cutoff

[Replay](../scripts/replay_tc_t2_ranked.py) · [T2 criterion](../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md) · [Numerical contract](tc-strict-product.md) · [Cold sign screen](strict-head-signs.md)

Consider a frozen bias-free softmax head with $C>1$ classes. Charge one full candidate scan before seeing the validation panel. Can we then skip further full scans without knowing which classes the next queries will emphasize? The reusable information here is a short list of class identities and a bound on the remaining overlap under **any** matching of the remaining classes.

## The certificate

Use $p=\mathrm{softmax}(Wx)$, $q=\mathrm{softmax}(Wv)$, candidate label $y$, validation label $t$, feature dot $H=x^\top v$ and score $H(p-e_y)^\top(q-e_t)$. Accept strictly above zero. Set the own-label slots to zero to obtain $p^0,q^0$, and sum these directly to get $P,Q$. If $H=0$ reject. For $y=t$ the alignment before scaling is $(p^0)^\top q^0+PQ>0$, so accept iff $H>0$. For $y\ne t$ the alignment is

$$
A-B,\qquad A=(p^0)^\top q^0,\qquad B=p_t^0 Q+q_y^0 P.
$$

Retain the $k$ largest computed off-label candidate entries with IDs $K$, the shifted partition and anchor, $P$, an error factor and the rank summary below. For the panel take $S$ to be the union of every validation label and each query's $L$ largest off-label entries. Gather those head rows once. Recompute the candidate entries on $S$ and read $q^0$ at the cached IDs and at $y$. This gives all of $B$ and an inspected overlap $A_I$ on $S$ and $K\setminus S$, counted once.

Zero $K$ in $p^0$ and $S$ in $q^0$. Their dot is exactly the omitted overlap. Sort each remaining vector separately in decreasing order, with zero padding, to obtain $u,w$. Pairing these ranks maximizes the dot. Indeed, exchanging inverted partners increases it by the product of two nonnegative differences. For ranks $2^j$ through $\min(2^{j+1}-1,C)$, starting at rank one, store just the first entry and block sum. Partitioning at the block starts suffices. Then

$$
0\le A-A_I\le\sum_i u_iw_i\le
U=\sum_{D}\min\left(u_{\min D}\sum_{i\in D}w_i,\;
                       w_{\min D}\sum_{i\in D}u_i\right).
$$

Each bound follows by replacing one factor by its block maximum. The same formula with a single block gives a coverage control on identical probes. In real arithmetic splitting a block cannot increase its bound. The candidate side can still include probes outside $K$, and the validation side can include $K\setminus S$. This deliberate relaxation permits the same candidate summary for all panels.

Thus $A_I>B$ proves positive alignment and $A_I+U<B$ proves negative alignment. Reverse the sign decision when $H<0$. Any remaining ambiguity requests the guarded dense path. This extends the [representation idea](strict-head-signs.md#scope-of-the-representation-change) by isolating an entirely nonnegative remainder. Its size depends on concentration and its cost on reuse. Positivity by itself gives neither a small remainder nor a speed guarantee.

## Arithmetic obligations

Use the [guarded kernel assumptions](tc-strict-product.md#arithmetic-contract), the exact feature-sign repair and the [cached multiplier](../scripts/replay_tc_t2_signs.py). Ranks are taken on computed probabilities. The argument works for arbitrary inspected sets, including ties at their boundaries. Apply the rearrangement inequality to the **computed** vectors before inflating. On a frozen input the gathered FP64 dot follows the same lane additions as the original, independent of class count. The replay uses identical candidate tiles, appends the cached maximum before calling the same mass routine, then divides by the cached partition. It checks the anchor and every overlap between cached and probed entries. Tiny controls also compare all gathered logits bitwise. The mass routine takes at most 200,000 classes per row. The extra anchor requires $|S|<200{,}000$ for this implementation. Larger unions stop the replay. Both public four-query panels have $|S|\le2{,}052$ at the tested caps.

Let $s=1+2^{-32}$, $F_z=s/(1-r_z)$ for the kernel's FP64 logit radius $r_z\le10^{-4}$, and $G=F_x^2 F_v^2$. Write $a,b,u'$ for the computed inspected term, negative term and tail upper bound. Under the stated contract

$$
A\ge a/G,\qquad A\le G\,\mathrm{fl}(a+u'),\qquad b/G\le B\le Gb .
$$

Indeed each nonzero normalized entry has absolute log error at most $2r_z+2\cdot2^{-38}+2^{-35}+2\cdot2^{-53}$ from masses, partition and division. Each further nonnegative reduction of at most 200,000 entries costs below $2^{-35}$ in log error. Even allowing three such reductions beyond the two entries, and 32 rounded elementary operations, the extra log error beyond $2(r_x+r_v)$ is below $2^{-32}$. Minima preserve a common multiplicative bound, zero terms are exact and the contract keeps the products normal. The four slack factors in $G$ more than cover this allowance and factor construction since $(1-r)^{-1}\ge e^r$. Compare $a>bG^2s$ or $\mathrm{fl}(a+u')G^2s<b$, with the last $s$ covering comparison arithmetic. This is a written bound under imported assumptions. The Lean decision theorem does not verify this implementation.

## A gain and a boundary

Use nine classes, $H=1$, $y=0$, $t=1$, $k=1$, $L=0$. In unnormalized units take candidate masses $(1,1,b,a,1,1,1,1,1)$ and validation masses $(c,1,1,a,1,1,1,1,1)$ with $a=e^2$, $b=e^{9/4}$ and $c=e^{5/4}$. Divide all terms below by the same positive pair of partitions if normalized units are desired. The inspected overlap is $b$ and the negative term is $a+c+6+c(a+b+6)$. The four blocks charge $a^2,c+1,4,0$. The single block charges $a(a+6)$. Hence

$$
 b+a^2+c+5\approx72.58 < B\approx96.73 < b+a(a+6)\approx108.42 .
$$

Only the rank blocks certify rejection. The self-test realizes these logits on one BF16-exact head. Conversely, with three classes and both label probes and cached entries covering every relevant class, the padded tails may still pair entries from different classes. The near-zero control crosses the sign boundary at $e^a=1+\sqrt3$ for equal third-class logits $a$ and zero other logits. With one logit fixed at the nearest binary32 value and the other varied by one step either way, the label-only reader leaves one rejection for repair. Probing all classes certifies both accepts and the rejection. Another control has logit span 256 and both own-label probabilities round to one. Direct off-label sums still certify rejection.

## Reproduction and accounting

Run the following from the repository root using the guarded shared library built without reassociation or contraction. The panel commands are for a host with sufficient headroom.

~~~sh
python3.11 -B scripts/replay_tc_t2_ranked.py --lib "$LIB" --self-test
python3.11 -B scripts/replay_tc_t2_ranked.py --lib "$LIB" --trace "$CAPTURE/head_public_code.npz"
python3.11 -B scripts/replay_tc_t2_ranked.py --lib "$LIB" --trace "$CAPTURE/head_public_prose.npz"
~~~

The self-test uses seed 2421, checks 30 rank rows and compares 268 decisions with the [exact comparator](../scripts/exact_tc_t2_fallback.py). Public runs use the pinned four queries at indices 0, 12, 24, 36. An exploratory offset of one shifts all four together. Both $L=0$ and $L=512$ use $k=512$. Candidate payload is $32+12k+16(\lfloor\log_2 C\rfloor+1)$ bytes per row, or 6,464 bytes at $C=151936$. Count the head maximum norm separately. Query payload includes all off-label probabilities, off-label sums, factors, rank blocks, IDs and slot map. Gathered binary32 weights are reported separately. Figures are retained array payloads, excluding common inputs, temporary arrays and allocator overhead.

For $N$ candidates and $J$ queries charge $NC$ setup products, $JC$ validation products and $N|S|$ shared probes even on shortcuts. Per-query probe requests precede union. Per-query repair demand uses the shared probes. If any query abstains on a candidate, recompute all queries for that row once via guarded FP32. For $R$ such candidates this costs $RC$ candidate and $\mathbf1_{R>0}JC$ validation products. Each FP64 retry adds $C$ candidate products. Each directed audit or exact logit construction adds $C$ products on **each** side, aggregated separately from the per-query ordinary validation counts. Only $(N-R)J$ pairs avoid dense recomputation. The single-block check has no separate timing or repair run.

After one warm-up, alternate cap order for three samples. Charge each cap the same measured setup once per iteration. Total time combines norm scan, cache construction, query preparation, screening, row selection, guards and all repairs. Resident time subtracts only measured cache construction and head norm scans. The replay also reports input validation separately and added to the total. File loading, timed-run audits, the frozen guarded FP64 reference and checksums are outside the measurements. Require every flag, including redone pairs, to agree with the reference and every ledger to repeat. The decisive comparison is how much reuse pays for this extra state and setup against the guarded dense and normalizer-only controls. These small tests alone establish no panel speedup.
