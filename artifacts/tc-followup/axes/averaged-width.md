# Shared inputs can force the width to diverge, even for two output coordinates

Under [averaged product means](averaged.md#contract), the commuting projection test is necessary at both nuclear floors. We show why the **factor geometry** can still matter, with a two-dimensional family requiring unbounded width. We then give a matching order of growth and remove both full-rank assumptions in the [entire budget curve](averaged-prices.md). The width test is sufficient. It does not price every narrow factorization.

## The boundary example

For $0<t<1$ put $c=\sqrt{1-t^2}$, $v=(c,t)^\top$. Set
$$
 C_1=\operatorname{diag}(1,t),\qquad C_2=t v,\qquad h=(tc,t)^\top .
$$
Use $A=[I_2\ 0]$ and $B_i=C_i$ padded by zero rows to width $k\ge2$. Thus $B_2=B_1h$. Even at width two every coefficient is in range without a gauge. The projection test [(29)](averaged.md#the-invariant-at-both-floors) passes. Use
$$
     (e_1 e_1^\top,0)\quad\text{with probability }1-t,\qquad
     (I,vv^\top)\quad\text{with probability }t .
$$
Each floor is $t-t^2$.

**Rigidity.** Any attainment must give precisely this joint distribution of restored output projections. Indeed $P_1e_1=e_1$ almost surely since the first eigenvalue of its expectation is one. Therefore $P_1$ equals $I$ with probability $t$ and otherwise equals $e_1e_1^\top$. By support, $P_2=vv^\top$ with probability $t$ and otherwise vanishes. The two nonzero rank-one projections do not commute. This forces the displayed pairing.

A single mode cannot mix the two cases. Its **fixed** left axes must diagonalize all projections arising in that mode, and no basis contains both lines. Every active second-product mode therefore delivers a nonzero second product on every draw up to null events. Its rounded second private vector must have a nonzero entry. However the real centers obey $Y_2=\pm Y_1 R_1 h$. Every row of $Y_1$ has norm at most $\sqrt2$. With adjacent in-range rounding the probability of a nonzero scalar is exactly the magnitude of its center. Thus
$$
              1\le \sum_{j=1}^k |(Y_2)_j|
                \le k\sqrt2\|h\|_2\le 2kt .                         \tag{W3}
$$
This converse allows arbitrary dependence and any number of modes. For instance at $t=1/16$, width seven is impossible for joint equality. At the second floor alone the singular-axis partial identity still works. The issue is simultaneous attainment.

## A check on the original factors

Use $a=\operatorname{rank}A$, $b=\operatorname{rank}B$ for $B=[B_1\ B_2]$, $r=\operatorname{rank}[C_1\ C_2]$, $q_i=\operatorname{rank}C_i$, and $n=n_1+n_2$. Throughout $\|C_i\|_{\rm op}\le1$. In $\mathbb R^n$ compute
$$
 S=\operatorname{row}B\ \cap\ (\operatorname{row}C_1\oplus\operatorname{row}C_2),
 \qquad
 \gamma=\min_{i,\ u\in\operatorname{row}C_i,\ \|u\|=1}
                      \|\Pi_S\iota_i u\| .
$$
Here $\iota_i$ inserts the vector into block $i$ with zeros in the other block and $\Pi$ denotes orthogonal projection. Ignore empty unit spheres and use one if both are empty. These are subspace intersections and least singular values. The test is positive since $\operatorname{row}C\subseteq S$ and $\iota_i u\perp\operatorname{row}C$ would imply $C_i u=0$. Independent full-column-rank input blocks together have $\gamma=1$ when the concatenation has full column rank. A small $\gamma$ records a dependence of the two private inputs that limits their independent scaling.

**At both floors.** Test (29) is necessary and sufficient if
$$
        k\ge a+b+2r+2Q_0(q_1+q_2),\qquad
        Q_0=\max(2,\lceil1/\gamma\rceil).                           \tag{W4}
$$
Charge up to $m(m+1)+1$ preinstalled modes as in the projection test. In the example $S$ is the graph of $x\mapsto h^\top x$. Projection from the first block has least singular value $1/\sqrt{1+\|h\|^2}$, from the second $\|h\|/\sqrt{1+\|h\|^2}$. Thus $\gamma$ has order $t$ near zero. Equations (W3) and (W4) give minimum width of order $1/t$ with just **two modes** sufficient at the upper bound. The number of modes alone cannot fix the small-width obstruction.

**At every budget.** Set $M=\max_i\sqrt{mn_i}$, $H=\lfloor(3+M)/2\rfloor$ and $Q=\lceil(2+M)/\gamma\rceil$. A sufficient test for the exact [bounded integer price](averaged-prices.md#construction-and-price), including infeasibility below $N_2$, is
$$
                        k\ge a+b+2r+2QHmn .                        \tag{W5}
$$
Use at most $mn+3$ modes. The lower bound ignores the factor spaces. To realize it select an optimal mixture with the support restriction below. No requirement to realize an arbitrary optimal representation is intended. Use $2k(m+n)$ scalar bits plus the rounded-up base-two logarithm of the mode count. Real transforms are free and can depend on the pair and budget. Paid fields include all zeros. Subspace tests, optimization, table installation, private sampling, dense transforms and decoding take extra work. No inference-time savings follow here.

## Realizing one mode

Fix the orthogonal axes $L,R_i$, let $R$ be their private block diagonal and put $A'=LA$, $B'=BR^\top$, $T=A'B'$. We need centers $XY=T$, with $\operatorname{im}X=\operatorname{im}A'$ and $\operatorname{row}Y=\operatorname{row}B'$. The [orbit lemma (W2)](finite-width.md#realizing-the-answer) supplies the invertible inner gauge. Use the [four slots per basis vector](finite-width.md#a-correlated-lift-for-test-3) to transmit $T$ with zero realized product. Add $a-r$ and $b-r$ zero-product slots to complete both spaces. This costs $a+b+2r$ slots.

To add **one deterministic signed unit** $\epsilon e_i e_j^\top$ to the realized product with zero real contribution, suppose for an integer $s\ge2$ that
$$
      \|\Pi_{\operatorname{im}A'}e_i\|\ge1/s,\qquad
      \|\Pi_{\operatorname{row}B'}e_j\|\ge1/s .
$$
Divide each projected vector by its squared norm to obtain $x,y$ with $x_i=y_j=1$ and norms at most $s$. Use two groups of $s$ slots, with center columns $x/s$ throughout and center rows $\epsilon y^\top/s$ in the first group, $-\epsilon y^\top/s$ in the second. Real products cancel.

* Draw $J$ uniformly from the $s$ positions. In row $i$ of both weight groups put a one at $J$ and zeros elsewhere. For every other row use a single adjacent draw repeated throughout the two groups.
* In input column $j$ put $\epsilon$ at $J$ in the first group and $-\epsilon$ at the cyclic successor of $J$ in the second, with other entries zero. For every other column repeat one adjacent draw throughout the first group and its negative throughout the second.

Each scalar has the prescribed adjacent law. Terms cancel outside entry $(i,j)$, where the cyclic displacement prevents cancellation. All centers stay in the required spaces. Add independent copies for the units of an integer array and pad unused slots with zero. The realized product is deterministic conditional on the mode.

For (W4) use the signed partial permutations constructed from (29). Each occupied row in original coordinates belongs to $\operatorname{im}C_i$ for its product and each occupied private axis belongs to $\operatorname{row}C_i$. The two projection bounds therefore hold with $s=Q_0$. At most $q_1+q_2$ signed units suffice, proving (W4).

## Why a budget optimizer needs only exposed coordinates

Use positive weights in [the lower bound (30)](averaged-prices.md#why-the-finite-cut-loses-nothing) with dual matrices $P_i$ there, unrelated to the projections in (29). Choose maximizing $P_i$ with image in $\operatorname{im} C$ and row space in $\operatorname{row} C_i$. Indeed a common reflection fixing the joint image and negating its orthogonal complement preserves both the targets and the set of atoms. So do separate right reflections fixing each individual row space. Averaging over these reflections preserves maximality by concavity and gives the indicated supports.

Every active atom is obtained by nearest integer rounding of $LP_iR_i^\top$. The active-mixture proof of (30) gives $\|P_i\|_{\rm op}\le 1+M/2$. At a nonzero integer the absolute pre-rounded entry is at least $1/2$. Consequently the original left axis projects onto the joint image with length at least $1/(2+M)$. The corresponding private axis projects onto $\operatorname{row} C_i$ with at least the same length. Projection of that embedded axis onto $S$ ignores its component orthogonal to $\operatorname{row} C_i$ and has length at least $\gamma/(2+M)$. These bounds imply both slot tests with $s=Q$. There are at most $Hmn$ signed units.

Restrict the bounded atoms to the stated **closed** projection tests at each nonzero position. For each positive weight pair their compact convex hull still has a mixture with the target means and the unrestricted minimum. On the slice at those means its upward loss set is closed. A point in the unrestricted slice outside that upward set could be strictly separated by nonnegative weights and then by positive weights by compactness. This contradicts the equal minima. This proves (W5) even at budgets priced only by a limit of positive weights. One can impose the extra projection inequalities directly in the algebraic search and take the attaining restricted mixture. This distinction matters since an arbitrary factorization of an output witness can fail the slot tests.
