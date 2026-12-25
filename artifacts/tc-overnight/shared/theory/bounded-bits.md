# Finite amplitude and the budget transition

This is the capped version of the [positive-bit family](attainment.md). We give the **entire finite-cap curve** for the four-state example with local deterministic encoders, its exact small-budget limit even for a joint stochastic encoder, and a sharp leading pair at **all alphabet sizes**. In this family joint knowledge changes both uncapped endpoints, yet gives no improvement in either optimal leading coefficient when the two errors must vanish together.

Use the public real scalar books, three fixed-length indices, one common weight decode, squared errors and identity transforms of [the exact-face theorem](exact-faces.md). Impose a common magnitude limit $A$ on every entry. No per-draw side information or decoder coin is allowed. Write $F_A(B)$ for the minimum first loss at second budget $B$, with infinity for an empty constraint. The finite-cap choices considered below are compact, so a feasible minimum exists.

## One bit per field, local deterministic operation

The four equally likely input triples are $(0,2,0),(1,4,0),(4,2,1),(4,2,2)$. Their product targets are $(0,0),(4,0),(8,4),(8,8)$. Call these states zero, low and the two highs. Assume $A^2\ge8$ and set $M=A^2$. Define
$$
 f(t)=\frac14\left[(4-Mt)_+^2+\frac{128t^2}{2+t^2}\right],
 \qquad g(t)=\frac{8t^2}{1+2t^2}\qquad(t\ge0).
$$
Let $t_*$ be the unique root in $(0,4/M)$ of
$$
 M(Mt-4)(2+t^2)^2+256t=0 .
$$
Then
$$
 F_A(B)=\begin{cases}
 +\infty & B<0,\\
 f\!\left(\min\{t_*,\sqrt{B/(8-2B)}\}\right)&0\le B<2,\\
 0&B\ge2 .
 \end{cases} \tag{1}
$$
The positive plateau before the final drop is part of the constrained answer.

**Lower bound.** At $B<2$ the second words used on 1 and 2 must differ, as sharing would cost at least $(4-8)^2/(2\cdot4)=2$. If the high weight were shared with either zero or low, the second predictions on those three states would have at most two levels to fit $0,4,8$. The same lower bound follows. Therefore zero and low share a different weight. Write $U\ne0$ for the high weight and $t$ for the absolute ratio of the other weight to $U$.

The zero second input must use one of the two positive-input indices. If it reuses that for $l\in\{1,2\}$ and the corresponding high prediction is $z$, the three affected residuals contribute $[(z-4l)^2+2t^2z^2]/4\ge l^2g(t)$. For the first loss, the low prediction has absolute value at most $Mt$. Input 2 is shared by zero and the two highs. Its optimal unconstrained high prediction is $16/(2+t^2)$, by minimizing $2(z-8)^2+t^2 z^2$. This gives $F_A(B)\ge\min_{g(t)\le B} f(t)$.

**Construction.** For $0\le t\le4/M$ take $U=A$, the other weight $tA$, first words $16/((2+t^2)A)$ at input 2 and $A$ at input 4, second words $4/((1+2t^2)A)$ at inputs 0 and 1 and $8/A$ at input 2. These respect the cap and attain $(f(t),g(t))$. On $[0,4/M]$ the function $f$ is strictly convex since $4/M\le1/2$ and the second derivative of $t^2/(2+t^2)$ has the sign of $2-3t^2$. Its derivative changes from negative to positive and has the displayed root. Beyond this interval $f$ is increasing. This proves the stated minimization. At $B\ge2$ use weight 0 at zero and $A$ everywhere else, first words $4/A,8/A$ for the low and high target respectively and second words $2/A,8/A$ at inputs $\{0,1\},\{2\}$. This gives $(0,2)$.

For example with $A=4$ and $B=4/33$, the binding ratio is $1/8$, below $t_*$. The optimum is $161/129$. At the same cap **zero** first loss requires budget 2. The [rational replay](bounded_bits.py) also brackets $t_*$ without a floating-point solve. With exact real arithmetic (1) needs one fixed-degree monotone root and scalar operations independent of a budget sweep. For rational inputs bisection from $[0,4/M]$ reduces the width by half per step. Endpoint verification can keep the root in algebraic form.

## All alphabets and vanishing losses

Use $p=m+1,h=n+1$ and $q$ words in the three fields, with $m,n,q\ge1$. Put $Q=2q+1$, $a_i=4Q^i$, $b_j=qQ^j$, $c=2b_{n-1}$, $a_*=a_{m-1}$ and $N=2+mnq$. In addition to $(0,b_0,0)$ and $(1,c,0)$ the uniform source contains every $(a_i,b_j,l)$ for $0\le i<m$, $0\le j<n$, $1\le l\le q$. The high target pairs are $(a_i b_j,a_i l)$. Define
$$
 C_1=\frac{(ca_*b_0)^2}{N},\qquad C_2=\frac{2(ca_*)^2}{N}.
$$

**Theorem.** On any sequence of growing caps with both errors tending to zero,
$$
 \liminf A^4D_t\ge C_t\qquad(t=1,2), \tag{2}
$$
even for a joint stochastic sender. Both bounds are sharp simultaneously for deterministic local senders. In particular for either class
$$
 \lim_{A\to\infty} A^4F_A(b/A^4)
 =\begin{cases}C_1& b\ge C_2,\\+\infty&0\le b<C_2.\end{cases}
$$
More strongly, for each fixed $0\le b<C_2$ the unscaled $\liminf F_A(b/A^4)$ is positive.

**Proof of rigidity.** First fix a deterministic joint assignment admitting both errors tending to zero. All messages predicting nonzero products have the component structure of [the scale graph](scale-graph.md). A used pair has just one limiting label. Its incident words belong to the same active component for a nonzero label. Every active weight–private pair **within** one such component has a finite nonzero limiting product, even if the pair is unobserved. This follows by normalizing at a root and following the tree. There are $mq$ distinct positive second labels on the highs, since consecutive $a_i$ differ by a factor $Q>q$. Adding low requires at least $mq+1$ distinct second predictions. Hence all $p$ weight words occur on the positive-first states. The $nq$ ratios $b_j/l$ on the highs are distinct, with the low ratio diverging in magnitude or infinite. This needs at least $nq+1$ private pairs, so all $h$ first words occur on those states too. All these vertices are active.

Zero's first prediction must vanish, so its two active endpoints are in different components. There are at least two components. Every component contains a weight and a first word since every weight occurs on some positive-first state. Write $(p_C,h_C,q_C)$ for active counts in a component. Then $p_C\le m,\ h_C\le n$, and
$$
 mq\le\sum_C p_C q_C\le mq,\qquad
 nq\le\sum_C h_C q_C\le nq .
$$
The first inequality in each chain counts the high second products and ratios. All $q$ second words are therefore active, and every component containing one uses $m$ weights and $n$ first words. If $m>1$ or $n>1$ there is room for only one such component. If $m=n=1$, each component has a single first product. The low first target $2q$ differs from the high first target $4q$. Thus even here just one component serves the highs, and every active second word is used on the highs.

The high component contains exactly $m,n,q$ words. The other component has one weight and one first word and serves low, since no weight in the high component can multiply any second word to a limit of zero. The $mnq$ high target pairs are distinct. They exhaust its entire grid. For any fixed first word the normalized high weights have ratios that are powers of $Q$, since the first target set lies on that geometric progression. For a fixed second word the high weight products are distinct by the equality count $mq$. Their ratios are powers of $Q$, which forces a common $l$ because $1\le l\le q<Q$. The $m$ weights therefore traverse every $a_i$ once in increasing magnitude. After a common rescaling their limiting factors are the $a_i$, and the second factors are $1,\ldots,q$. At fixed $a_i$ all first factors then have to be exactly the $b_j$ by exhaustion. This argument also covers singleton lists.

A weight in the high component has nonzero limiting product with every first and second word used there. Thus the zero state must use the low weight, since it needs a vanishing second prediction. Its first word must come from the high component. Because the low first target is $c$, the cap gives $\liminf A|u_{\rm low}|\ge c$. On all the high first words $\liminf A|v_j|\ge a_* b_0$, and on all the second words $\liminf A|w_l|\ge a_*$, by pairing with the largest high weight. Zero contributes the first bound of (2) and the two zero second targets give the second.

A joint stochastic rule on this finite source is a mixture of finitely many deterministic tables at the **same** books. Along any subsequence witnessing a lower limit take a further subsequence of table probabilities converging on their simplex. Each table of positive limiting probability has both losses tending to zero and satisfies the bounds just proved. Sum those bounds over the limiting probabilities, discarding nonnegative costs on the other tables. This proves (2). The local choice in [the original family](attainment.md#the-family) gives both constants exactly for sufficiently large $A$. If $b<C_2$, even a subsequence with first loss tending to zero contradicts (2). This proves all the assertions.

## The unscaled loss inside the transition

For all alphabets and local senders, including common coins or private randomness, the exact unscaled limit at $b\ge0$ is
$$
 \lim_{A\to\infty} F_A(b/A^4)
 = \frac1N\left(c-\frac{\sqrt{Nb/2}}{a_*}\right)_+^2 . \tag{3}
$$

For a lower bound consider a feasible sequence with bounded first loss, taking a convergent subsequence of table probabilities as above. Every positively weighted limiting local table must realize all high second targets in the limit. At one high weight this exhausts $q$ distinct second words. At any one of the positive second inputs it uses $m$ distinct high weights. Neither zero nor low may use any high weight, since the local second word at 0 coincides with one at a positive input. There is exactly one remaining weight, which they both use. For all $q$ private words $\liminf A|w_l|\ge a_*$ by the largest high row. The smaller weight on zero and low therefore has magnitude $O(1/A)$ by the second loss, and the ratio of its magnitude to that of each high weight tends to zero by pairing both with the same second word. Every table of positive limiting mass must use this unique smallest-magnitude weight on both states, eventually. Writing it as $u$, summing just these two states gives
$$
 \limsup A|u|\le\sqrt{Nb/2}/a_* .
$$
The low first prediction is bounded by $A|u|$, giving the stated price. To attain the limit use the same local high books as before. Set $d=\min(c,\sqrt{Nb/2}/a_*)$, $u=d/A$ at zero and low, $v(c)=A$, $w(0)=w(1)=a_*/A$. The second error is $2(da_*)^2/(NA^4)$ and the first is $((c-d)^2+(da_*b_0)^2/A^4)/N$.

**One bit, joint stochastic sender.** For the four-state case $C_1=256,C_2=128$. The joint limit is
$$
 \lim_{A\to\infty} F_A(b/A^4)=\min\left(\frac{10}3,\frac{(4-\sqrt{b/8})_+^2}{4}\right). \tag{4}
$$
Both upper bounds follow from a fixed exact-second joint code and (3). To prove necessity, order the two weight magnitudes, writing $U\ge u\ge0$. Here $U>0$ for sufficiently large caps. Absolute values of all words suffice since the targets are nonnegative. Along a subsequence take limits of $u/U$ and of the joint table probabilities.

If the ratio has positive limit, normalize $U$ to 1, multiplying the private words by $U$. Every private word used by a table of positive limiting probability stays bounded since its products stay bounded there. Passing to limits yields a finite joint code exact on the second task and first cost no greater than the lower limit. The [joint exact face](exact-faces.md#joint-encoders-with-one-bit-per-field) costs at least $10/3$.

If $u/U\to0$, the two positive second targets require **different** second words on any positive-mass limiting table. A common word would give equal products or a ratio tending to zero or infinity. Each word therefore has $\liminf A|w|\ge4$ and gives a product bounded away from zero with the larger weight. Both zero second targets require $u$. Summing their costs as above gives $\limsup A u\le\sqrt{b/8}$. Thus the low first error alone gives the second bound inside (4). Taking the smaller bound over the two cases proves (4).

## Boundaries, checks and scope

At $b=0$ the joint limit is $10/3$ and the local limit 4. At $b=8$ they agree at $9/4$. At $b=128$ both vanish and (2) instead determines the leading price. These are budgets $b/A^4$ on the original squared losses. Holding a positive unscaled budget fixed asks a different question. The [graph method for different exponents](critical-paths.md) applies to arbitrary finite sources and compact sets of kernels. Equations (2)–(4) use the special structure of this family. The exact **finite** formula (1) assumes deterministic local assignments.

The [checker](bounded_bits.py) calculates the finite-cap construction and lower bounds, scriptable root brackets and the sizes of the small assignment classes. Compare `python3.11 -B bounded_bits.py` with [the output](bounded_bits.txt). The asymptotic claims rely on the arguments above. These tests do not make the source representative of model checkpoints. The [empirical fixed-grid study](../../reports/shared.md) has a different contract.
