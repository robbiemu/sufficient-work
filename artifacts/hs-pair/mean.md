# From integer directions to a shared sign word

The [near-mean probe consequence](sparse.md) implies a necessary condition involving **actual signs**. It can be combined with the [signing estimate](bias.md) in the other direction. The hypotheses still differ on how concentrated the weights can be.

All orders are dyadic. Use a fixed number $m$ of raw order-$n$ sign Hadamards $A_i$. They may be independent, or just $A$ and $AD$ for a relative sign diagonal $D$. For known row weights $0\le w_{iy}\le1$ put
$$
      Q(x)=\frac1{mn}\sum_{i,y} w_{iy}(A_i x)_y^2,\qquad
      \mu=\frac1{mn}\sum_{i,y}w_{iy}.
$$
Thus $0\le Q(x)\le\|x\|^2$. Write $Q(x)=x^\top Kx$. The diagonal of $K$ is constant $\mu$, so the mean on independent signs on a set $J$ and zero elsewhere is $\mu|J|$.

## Necessary, for dense weights

Suppose HS takes near-linear deterministic scalar probes just on single normalized indicators of the densities in [the sparse consequence](sparse.md), including the prescribed half for the exact-product implication. Fix constants $\mu_0,a_0>0$, $0<\epsilon<1$. For every $\mu\ge\mu_0$ and prescribed $J$ with $|J|\ge a_0 n$, in $\widetilde O(n)$ probes one can find $z$ supported on $J$, **a sign on every site of $J$**, with
$$
                   Q(z)\le(1+\epsilon)\mu|J|,                       \tag{1}
$$
and report all $A_i z$ exactly. A super-near-linear probe lower bound for this sign choice, even without the report, would obstruct unrestricted HS. The sufficient condition in the second section needs control even when $\mu$ tends to zero after normalization.

Let $\gamma=\epsilon\mu_0/64$. Choose a fixed positive dyadic $a\le a_0\gamma^2$. Use the prior result with tolerance $\epsilon/4$ on arbitrary sets of $an$ live coordinates and these same weights. It supplies an odd integer direction $u$, zero outside the set, of height at most a common integer $U=\operatorname{polylog}(n)$, with $\|u\|^2\ge an$ and $Q(u)\le(1+\epsilon/4)\mu\|u\|^2$. Its exact products are available at the same probe scale.

Set $\beta=(1+\epsilon/2)\mu$, $P(x)=\beta\|x\|^2-Q(x)$ and start at $x=0$. While at least $an$ sites in $J$ satisfy $|x_j|\le1-\gamma$, take any $an$ of them and the preceding direction there. Use
$$
                           x\leftarrow x\pm (\gamma/U)u
$$
choosing the sign with the larger $P$. The exact products of $x$ are maintained by addition. No site leaves the unit interval in absolute value. Averaging the two choices shows a gain at least $(\gamma/U)^2(\epsilon\mu/4)an$ at every step. Since $P(x)\le\beta |J|$, only $O(U^2/(\gamma^2\epsilon a))$ steps are possible. Every adaptive request meets the same constant-fraction premise.

Round each coordinate on $J$ to a nearest sign. Then $\|z-x\|^2\le\gamma^2 |J|+an\le2\gamma^2|J|$. Since $\|K\|\le1$,
$$
 Q(z)\le Q(x)+(\|z\|+\|x\|)\|z-x\|
       \le(\beta+2\sqrt2\gamma)|J|\le(1+\epsilon)\mu|J|.
$$
For the last exact products apply the [row-sum implication](../hs-safe/align.md) to the signed subset, writing it as a half-difference of full sign vectors. No conditional probability or expected run time is involved. This argument only promises probe complexity. In particular the large amplified instances in the premise can use exhaustive computation.

## Sufficient for the fully mixed pair, if the weights can concentrate

Suppose (1) and the report are available in near-linear probes with the fixed tolerance $\theta=10^{-5}$ for a full support and **all** nonnegative weights. Normalizing the weights by their maximum is allowed and the zero-weight case can use uniform weights. Require this only for the $m$ matrices $F D_i$, where $F$ is an arbitrary private sign Hadamard and $D_i$ are prescribed sign diagonals. For two inputs one may take $D_1=I$.

Consider the [block layout](scramble.md) with known label maps and signs, $B$ blocks of width $n$, $d=Bn$, and $B/n\ge10^{12}\ln(4md)$. Use any fixed number $m$ of flat inputs, with **arbitrary** relative signs, including half different inside every block. No common alignment of the output partitions or outer Walsh is needed. Each $F_b$ can be queried through representatives of its physical labels.

Work in the local units
$$
            x_{iby}=(F_b D_{ib} z_b)_y/n,\qquad |x_{iby}|\le1 .
$$
At test $(i,r)$ start $w_{ir}=1$. In block $b$ take weights $\sum_{r:\ell_b(r)=y} w_{ir}$ at $(i,y)$ and request the sign and exact products. Equation (1) gives
$$
             \sum_{i,r}w_{ir} x_{ib,\ell_b(r)}^2
                       \le\frac{1+\theta}{n}\sum_{i,r} w_{ir}.
$$
Multiply each weight by $\exp(\theta x_{ib,\ell_b(r)}^2)$. By the secant on $[0,1]$ and $e^\theta-1\le\theta(1+\theta)$, the total grows by a factor at most $\exp(\theta(1+\theta)^2/n)$. Hence
$$
     \frac nB\sum_b x_{ib,\ell_b(r)}^2
           \le(1+\theta)^2+\frac{n\ln(md)}{\theta B}\le1+10^{-4}.
$$

Form the $md$ by $B$ matrix of remaining block-sign coefficients $\sqrt{n/B}\,\sigma_b(r)x_{ib,\ell_b(r)}$. This is known from the reports and public layout. Each row satisfies the last squared-norm bound, each entry has absolute value at most $\sqrt{n/B}$, and the column Gram is $mn I$. For the last identity, within each input the columns are normalized transform images of disjointly supported vectors of squared length $n$. Thus (3) of [the discrepancy lemma](bias.md#a-discrepancy-lemma) holds, since $m$ is fixed, $B\ge n$ and $d=Bn$. Choose the guaranteed block signs by free search. Multiplying each local word by its block sign gives **one sharp HS answer**. The $B$ local calls cost $\widetilde O(d)$ probes altogether. This applies to the fully mixed test of [the comparison](profile.md) for sufficiently large widths. As there, absorb any unknown overall signs of the private rows by using representatives on the outer zero slice.

There is a specific way to test the gap. Start with the prescribed mixed pair and the above exponential updates. The bound on total weight gives no constant lower bound on the mean after normalization by the largest aggregated label weight. In the aligned case all $B$ copies of a given label evolve together. The first section gives no relative control when only a vanishing fraction of the weights carry the mass. Concentration on just one label of one table is easy by a row read and balancing against that row. For example on Walsh with weight only on row zero, alternating signs give zero instead of the uniform mean. The intermediate regime, and the weight profiles actually reached by the procedure, are the important tests. It remains open whether cheap row sums can handle these simultaneous choices. Even a positive result would still leave the general table layout, real inputs and charged selection.
