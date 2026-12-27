# A sharp exponent and a permanent gap for the same products

Keep the [980-bit source](../dependence/README.md#the-980-bit-case) and add only zero channels. Pay all $70k$ bits at width $k\ge14$. Allow every orthogonal change of the outer axes and every invertible inner change. At the second product's nuclear floor, how close can the first loss get to the optimum $P$? Let $g_q(k)$ be the infimum of the first loss **minus** $P$, requiring mutual independence in every set of at most $q$ scalar fields.

| Required independence | Excess at the exact second floor |
|---|---|
| Pairs | $g_2(k)=0$, attained for every $k\ge14$ |
| Triples | $g_3(k)\ge c/\sqrt k$ for a constant $c>0$ independent of width |
| Fours or full | $g_4(k)\ge c'>0$ uniformly in width, with exactly the same prices as full independence |

A [separate construction](../padded-triples/README.md) gives $g_3(k)\le C/\sqrt k$. Together these bounds mean an excess tolerance $\epsilon$ costs order $\epsilon^{-2}$ channels under triple independence as $\epsilon\downarrow0$. No finite width achieves zero with triples. The constants in the lower bounds here are existential. The [fixed-width proof](../dependence-gap/README.md) gives a numerical lower bound $1/8192$ at width 14.

[Plan](../../plans/padding.md) · [Pairwise attainment](../two-wise/README.md) · [Test at any supplied width](../threewise-source/README.md) · [Checks](check.py) · [Transcript](check.txt)

## The source and what is fixed

Use the [conditional ternary contract](../network-width/README.md#contract-and-orbit), one deterministic design, no clipping, real axes supplied free and a joint encoder. Each field rounds adjacently on $\{-1,0,1\}$ and preserves its scalar mean. The shared weight is drawn once. Independence of pairs gives both product means. Loss is expected squared Frobenius error on each product. Put $D$ equal to the oriented incidence matrix of the complete graph on five vertices, with edges in lexicographic order. The unrotated products are
$$
 C_1=\binom{I_{10}/2}{bD},\quad b=1/128,\qquad
 C_2=\binom{\operatorname{diag}(1,\ldots,10)/16}{0},\quad
 N_2=495/256,\qquad P=10875/4096 .
$$
Use any rank factorization of $C=[C_1\ C_2]$ at rank 14. Thus the weight image consists of vectors whose bottom five entries sum to zero. The private row space is
$$
 S=\{(y,v):\ y-v\operatorname{diag}(8/j)\in\operatorname{row}D\}.       \tag{1}
$$
Padding preserves both spaces before the outer axes are applied. Enlarging either space is a different experiment. For instance a full row rank weight can attain the endpoint independently at width 15.

## Where the fourth letter enters

Write one decoded entry as $Z=\sum_\ell U_\ell V_\ell$ with scalar centers $x_\ell,y_\ell$. In this paragraph let $a=|x_\ell|$, $b'=|y_\ell|$, $p_\ell=ab'$ and $d_\ell=\operatorname{dist}(x_\ell y_\ell,\mathbb Z)$. Under four-wise independence the terms have zero cross covariance, giving
$$
 \operatorname{Var} Z=\sum_\ell p_\ell(1-p_\ell)
                     =\sum_\ell d_\ell(1-d_\ell).                        \tag{2}
$$
All these means and losses are reproduced by independent rounding at the same centers. This equivalence holds for every budget in the stated model.

With triples, project the centered $Z$ onto the mutually orthogonal centered individual letters. The covariance with $U_\ell$ is $y_\ell\operatorname{Var} U_\ell$, and similarly for $V_\ell$. Zero variances contribute zero. Its squared length bounds the variance from below.
$$
 \operatorname{Var} Z\ge\sum_\ell B_\ell,\qquad
 B_\ell=p_\ell(a+b'-2p_\ell)
       =p_\ell(1-p_\ell)-a(1-a)b'(1-b').                                 \tag{3}
$$
In particular $B_\ell\ge 2p_\ell^{3/2}(1-\sqrt{p_\ell})\ge d_\ell^{3/2}/2$. For $p_\ell\le1/2$ use $2(1-1/\sqrt2)>1/2$. For $p_\ell\ge1/2$ rationalize the last factor and use $2p_\ell^{3/2}/(1+\sqrt{p_\ell})\ge1/(2\sqrt2)\ge\sqrt{1-p_\ell}/2$. Thus
$$
                 \sum_\ell d_\ell\le k^{1/3}(2\operatorname{Var}Z)^{2/3}. \tag{4}
$$
At a cancellation of many tiny terms (4) can be costly. A single-output control takes $k$ pairs with both centers $k^{-1/2}$ and opposite signs in equal numbers for even $k$. The sum of the distances is one and the projection variance is $2/\sqrt k-2/k$. This checks the scale in (3) without asserting a joint law attaining just that variance.

## One fractional contribution when variances add

Suppose along a sequence the entry means tend to $t\in[-1,1]$, the variances tend to $|t|-t^2$ and
$$
              \sum_\ell d_\ell(1-d_\ell)\le\operatorname{Var} Z+o(1).
$$
Let $d=\operatorname{dist}(t,\mathbb Z)$ and $H=\sum_\ell d_\ell$. Then $\liminf H\ge d$ by the triangle inequality on the circle and $H\le 2d(1-d)+o(1)\le1/2+o(1)$. Since
$$
 \sum_\ell d_\ell(1-d_\ell)
    =H(1-H)+\sum_{\ell\ne j}d_\ell d_j ,
$$
strict increase of $z(1-z)$ on $[0,1/2]$ gives $H\to d$ and vanishing cross terms. For $d>0$, $H(H-\max_\ell d_\ell)$ is bounded by those cross terms. Hence one contribution has distance tending to $d$ and all the others together have distance tending to zero. At $d=0$ the entire distance sum vanishes.

## Four-wise independence and arbitrary private spaces

There is a general consequence for the [distinct-diagonal incidence family](../threewise-source/README.md#setting) at minimal weight rank with **any** supplied private space. The following are equivalent under four-wise or full independence.

1. With arbitrary finite padding, some sequence has $D_2\to N_2$ and $D_1\le P+o(1)$, using the respective family prices.
2. Some finite padding attains $(P,N_2)$ exactly.
3. The [integer correction test](../threewise-source/README.md#an-integer-test-with-arbitrary-padding) passes.

Only the first implication to the second needs proof. Take a convergent subsequence of the outer rotations. Integer second moments bound the oriented entrywise costs, so the [endpoint geometry](../dependence/README.md#geometry-at-the-endpoint) forces both costs to their minima at this ceiling and forces the output variances entry by entry to their individual minima. Relabel and sign so the limiting targets are the original pair. The [stabilizer argument](../threewise-source/README.md#setting) gives convergence of the private spaces to the supplied one, and the weight images converge to the joint image.

Each channel gives a bounded rank-at-most-one matrix of products of centers. By (2) and the preceding paragraph mark at most one channel for each fractional target. Take a subsequence on which the same cells share marks, and take limits of the bounded list of marked matrices. All other matrices can be rounded entrywise to integers with total absolute change tending to zero. Every recurring rounded matrix, from a finite alphabet, has rank at most one and the required limiting row and image inclusions. Indeed pick one occurrence along a subsequence and use convergence of its error to zero. Eventually all such matrices are recurring. Their integer **sum** is bounded because the target sum and the finitely many marked matrices are bounded. Pass to a subsequence where this integer sum is constant and take a finite realization of it from a late member.

Together the marked limits and these integer channels sum to the required targets. Exactly one term is fractional at each fractional entry and none at the zeros. The [rank-one reconstruction](../threewise-source/README.md#a-finite-test-at-the-supplied-width) factors each nonzero term into in-range centers and fills any missing private dimensions using zero weights. Arbitrary finite padding pays for all of this. This proves attainment. If the test fails, some uniform $\eta>0$ therefore gives $D_1\ge P+\eta$ whenever $D_2\le N_2+\eta$, at every padded width. The [rank test](../dependence/README.md#family-and-theorem) excludes exact attainment for the original rank-14 pair, as required.

## Triple independence on the rank-14 source

Suppose to the contrary that along some sequence with $D_2=N_2$ the excess $\delta=D_1-P$ satisfies $\sqrt k\,\delta\to0$. Bounded widths are already excluded by the fixed-source proof. Restore the optimal limiting axes as above. Denote the transformed centers in a channel by a bottom weight column $x\in[-1,1]^5$ and a joint private row $(y,v)\in[-1,1]^{20}$. The bottom image tends to the centered five-space and the private space tends to (1). At the second floor the top ten axes are fixed up to signed permutations, so each bottom weight belongs to the rotated centered space, even before taking limits.

Call the bottom entries outside the incidence support **forbidden**, including the entire bottom second product. For each such entry (4) gives a sum of distances tending to zero. Indeed the second product there is zero almost surely. In the first product the [checked stability estimate (2)](../dependence-gap/README.md#how-much-rotation-and-unwanted-output-can-be-hidden) gives the sum of forbidden second moments at most $8\delta/7$ once $\delta<b/64$. Use $C+(8/7)B+16bA\le8\delta/7$ there. Its axis estimates use just the products, the weight image and the ceiling, so they apply at every padding. [Audit](../../reviews/dependence-gap/review.md)

Consider the channel matrices $Q=x(y,v)$, restricted to the bottom five rows.

**Small matrices.** If $\max|Q_{ij}|<1/2$, all distances are simply magnitudes. The sum of the magnitudes of **all** their entries tends to zero. Otherwise the ratio of forbidden mass to total mass must tend to zero for some nonzero channel subsequence. Normalize those individual matrices to unit absolute sum and pass to a limit. This would be a nonzero rank-one matrix in the limiting spaces supported only on allowed incidences. Its nonzero columns sum to zero in their coordinates, so each uses both endpoints of its own edge. Proportional columns can then use just one edge. But (1) contains no row supported solely on one first-task edge, by the triangle relation. This is impossible.

**Large matrices.** For any sequence of channels with $\max|Q_{ij}|\ge1/2$, pass to a convergent subsequence of their centers. In the limit all forbidden products are integral. We claim that $x$ is integral and all entries of $Q$ are in $(1/315)\mathbb Z$.

If $x$ has a fractional component it has at least two by zero sum. Every nonzero private entry must avoid both forbidden positions, so $v=0$ and $y$ can be supported only on the one edge containing both components. This contradicts (1). Thus $x$ is integral and has at least two unit components. Then $v$ is integral. A fractional $y_j$ would require every nonzero component of $x$ to be an endpoint of $j$. Hence every other $y_f$ is integral. The signed sum of $y-v\operatorname{diag}(8/j)$ around any triangle through $j$ vanishes. The common denominator of the ten ratios is 315, proving the claim.

In particular the maximum of $|x_i|(1-|x_i|)$ over all large channels and bottom rows tends to zero, by subsequence compactness. For any fixed private coordinate $y_j$ the sum of $|y_j|(1-|y_j|)$ over the large channels stays bounded. To see this, each large channel has some $|x_i|\ge1/2$. Sum the projection contributions $|x_i|^2|y_j|(1-|y_j|)$ in (3) over all five rows and use bounded output variances. Consequently the subtracted terms in (3) for any fixed incidence entry sum to $o(1)$ on large channels. The small channels contribute $o(1)$ even to the full sum of variances in (2).

Now apply the one-fraction argument at a positive incidence with target $b=1/128$. Its variance tends to $b(1-b)$ by the entrywise equality at the limit. There must be one large-channel product whose distance to the integers tends to $1/128$. This contradicts the denominator 315 in every large-channel limit. Thus $\inf_k \sqrt k\,g_3(k)>0$.

The distinction concerns an independence constraint on **all** scalar letters. It does not price a random seed, the real axes or a service with a weight committed before seeing the requests. Whether the same lower exponent holds for every other private space failing the integer test is open.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/padding-gap
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
