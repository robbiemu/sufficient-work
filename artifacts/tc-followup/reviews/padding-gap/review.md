# Independence gaps under arbitrary zero padding

**Supported.** For the distinct-diagonal incidence family with minimal weight rank and a fixed supplied private row space, failure of the arbitrary-padding integer test implies a positive four-wise gap uniform over all finite widths. The gap persists in a neighborhood of the second nuclear floor. For the original 980-bit source at the exact floor, every triple-independent design has first excess at least $c/\sqrt{k}$ for some $c>0$. This internal Codex audit checks the [proof](../../axes/padding-gap/README.md) at SHA-256 `e1f8485e750d9c56c2be1db8eb6a2ba16598aef23be5bfa2bd27dd63595e7289` and the [source manifest](../../axes/padding-gap/SHA256SUMS) at `6e597a052e84973e098619315ab277d22a0a5d896ec5d300f0dad88411725e08`.

## The limiting axes and individual variances

One deterministic design fixes the common outer weight axes, separate private axes and a shared invertible inner change. A single rounded weight serves both tasks. Each letter has its adjacent ternary law, and pair independence gives the required product means. On the original pair the payload is $70k$ bits, including constant fields. Zero padding preserves the two factor spaces. [Contract and orbit](../../axes/network-width/README.md#contract-and-orbit)

Take a subsequence of outer rotations when $D_2\to N_2$ and $D_1\le P+o(1)$. The inequality $\mathbb E Z^2\ge|\mathbb E Z|$ bounds the cost by a continuous function from below. At the limit the second nuclear floor and distinct singular values fix the top and second private axes up to signs and permutations. The simplex equality and $a>nb$ force signed coordinate inclusion on the centered bottom subspace and a signed permutation on the first private side. Restore the displayed targets. Any net limiting turns preserving them act by the same signs on all three top and private blocks. Incident edge columns have nonzero inner product, forcing all these signs to agree. Thus the private spaces converge to the original $S$. Minimal weight rank fixes the image to the joint image. The surplus $\sum(\mathbb E Z^2-|\mathbb E Z|)$ tends to zero in each task, so every entry of limiting mean $t$ has variance tending to $|t|-t^2$. [Endpoint geometry](../../axes/dependence/README.md#geometry-at-the-endpoint) · [Stabilizer and private space](../threewise-source/review.md#restoring-the-two-spaces)

## Four letters and a finite exact realization

For fixed centers the variance of one channel product is $p(1-p)$, where $p$ is the magnitude of its mean. Independence of every four letters kills the cross covariances in each entry. Independent sampling therefore gives the same two losses at every budget. Put $d_\ell=\operatorname{dist}(x_\ell y_\ell,\mathbb Z)$, $H=\sum_\ell d_\ell$ and $d=\operatorname{dist}(t,\mathbb Z)$. The triangle inequality modulo integers gives $\liminf H\ge d$. Since $d_\ell\le1/2$, the variance bound gives $\limsup H\le2d(1-d)\le1/2$. The identity
$$
\sum_\ell d_\ell(1-d_\ell)
=H(1-H)+\sum_{\ell\ne j}d_\ell d_j
$$
and strict increase of $z(1-z)$ on $[0,1/2]$ give $H\to d$ and vanishing cross terms. This also covers the half-integer target. When $d>0$, the cross terms dominate $H(H-\max_\ell d_\ell)$, leaving a single marked term up to vanishing total error. At an integral target $H\to0$.

There are finitely many target entries. Pass to a subsequence fixing their pattern of shared marks and take limits of the bounded marked matrices. Across *all* unmarked matrices the total entrywise rounding error tends to zero. Each recurring rounded matrix is therefore a limit of individual rank-at-most-one matrices obeying both subspace inclusions. Minors and orthogonal projections preserve these properties in the limit. The alphabet of rounded matrices is finite, so eventually every type present recurs. Their integer sum is bounded, even when opposite types have growing multiplicities. Fix the sum on a subsequence and retain one late finite multiset having that sum.

The marked limits and that multiset now give $C$ with one fractional contribution at each fractional target. Each nonzero term factors in range using a largest entry as pivot. The factors span the required weight image because their product has the full joint rank. Scaled private basis complements on zero weights restore $S$, and extra zeros can bring the width up to the supplied width. The orbit criterion yields an admissible finite padded design. This proves the implication to exact attainment. The finite integer test then gives the stated equivalence. If its failure admitted designs with $D_2\le N_2+1/j$ and $D_1\le P+1/j$ for every $j$, this argument would construct an exact design. [Integer correction test](../../axes/threewise-source/README.md#an-integer-test-with-arbitrary-padding)

## Three letters at the original second floor

For magnitudes $a_\ell,b_\ell$ and $p_\ell=a_\ell b_\ell$, the projection onto the mutually orthogonal centered scalar letters has squared norm
$$
\sum_\ell \big[b_\ell^2 a_\ell(1-a_\ell)+a_\ell^2 b_\ell(1-b_\ell)\big]
=\sum_\ell B_\ell .
$$
Triple independence gives the individual covariances used here, including when other channels share the output entry. Constant letters contribute zero. AM–GM gives $B_\ell\ge 2p_\ell^{3/2}(1-\sqrt{p_\ell})\ge d_\ell^{3/2}/2$. Hölder then gives $H^3\le4k(\operatorname{Var} Z)^2$.

Suppose $\sqrt{k}\,\delta\to0$ for first excess $\delta$ at $D_2=N_2$. At the restored axes the sum of the off-edge first-task bottom second moments is at most $8\delta/7$ once $\delta<b/64$. Indeed the stability estimate gives $F\le C+8B/7+16bA\le(8/7)(A+B+C)\le8\delta/7$. All three terms measure the oriented products and their surplus, so this step holds at every width. The second-task bottom second moments are exactly zero. The projection inequality now bounds each forbidden distance sum by $(16\sqrt{k}\,\delta/7)^{2/3}$. The number of output entries is fixed. [Stability estimate (2)](../../axes/dependence-gap/README.md#how-much-rotation-and-unwanted-output-can-be-hidden) · [Check of constants](../dependence-gap/review.md#checking-the-geometry)

For a small bottom outer product, whose entries have magnitude below $1/2$, distance is magnitude. If the small matrices had positive total mass along a subsequence, some individual ratio of forbidden to total mass would tend to zero. Normalizing those matrices to unit entrywise absolute sum retains rank one and the subspace constraints. The nonzero limit would be supported on incidences. Every nonzero column sums to zero and must use both ends of its edge. Proportional columns then permit only one edge. Its private singleton violates a triangle relation in $S$ with the second block zero. Thus the total small mass vanishes.

In a large-channel limit, all forbidden products are integral. A fractional bottom weight would have at least two fractional coordinates by zero sum. Any nonzero private coordinate would need both of them as ends of its edge, forcing the same excluded singleton. Hence all bottom weights are integral and at least two are units. All second private coefficients are integral. A fractional first coefficient can occur at only one edge, since that edge must contain every unit weight.

For a fixed private coordinate $y_j$, every large channel has a bottom weight of magnitude at least $1/2$. The projection bound summed over the five output rows gives
$$
\sum_{\ell\ {\rm large}} |y_{\ell j}|(1-|y_{\ell j}|)
\le 4\sum_i\operatorname{Var} Z_{ij}=O(1).
$$
Compactness of the individual large channels gives $\max_{\ell,i}|x_{\ell i}|(1-|x_{\ell i}|)\to0$ on that set. The summed product of the two letter variances therefore tends to zero. Small channels have vanishing total $p_\ell$. This proves $\sum_\ell d_\ell(1-d_\ell)\le\operatorname{Var} Z+o(1)$ at each incidence.

There is a direct final check at edge 12. If $y_{12}$ were fractional in a large-channel limit, all other first coefficients would be integral. Put $z_j=y_j-(8/j)v_j$ in the incidence row space, with $j$ the one-based lexicographic edge index. The relation $z_{12}+z_{23}=z_{13}$ puts $5y_{12}$ in $\mathbb Z$. The relation $z_{12}+z_{24}=z_{14}$ puts $3y_{12}$ in $\mathbb Z$. Hence $y_{12}$ is integral. At its positive incidence, $\max_\ell d_\ell\to0$ by compactness of the large channels and the vanishing small mass. The triangle inequality gives $\liminf H\ge b$. Consequently $\liminf\sum d_\ell(1-d_\ell)\ge b$, exceeding the limiting variance $b(1-b)$ by $1/16384$. This contradiction independently confirms the proof's broader denominator-315 step and gives $\inf_{k\ge14}\sqrt{k}\,g_3(k)>0$.

## Checks and scope

The [exact controls](check.py) use the four-bit output $AB-CD$. All triples are fair independent under the even-parity, full-uniform and odd-parity laws. Their projection norm squared is $1/4$ and their variances are $1/4,3/8,1/2$, respectively. A two-row example has shared marked terms and arbitrarily many nearly integral pairs with opposite signs. Rounding the unmarked pairs costs $2/n$ in private-row absolute sum and restores the same integer sum at every sample width. The controls also check all ten possible nonempty incidence rectangles and both signed triangle residues at edge 12. [Transcript](check.txt)

The lower constants are existential. The triple exponent here uses the exact second floor and the original private space. The matching upper estimate comes from the [separate construction](../../axes/padded-triples/README.md). Open parts of OP4 include priced transform information, finite-rate clipping, general vector codebooks and nested-lattice index costs under factor reuse. [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

The following commands reproduce the checked transcripts from the checkout root with Python 3.11.15. [Pinned inputs](inputs.sha256)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for node in axes/dependence axes/two-wise axes/threewise-source axes/dependence-gap \
  reviews/threewise-source reviews/dependence-gap reviews/simplex-price \
  axes/padding-gap reviews/padding-gap
do
  d="$x/$node"
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
