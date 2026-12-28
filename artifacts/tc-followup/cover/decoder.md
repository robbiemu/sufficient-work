# What seven shared bits can guarantee

**At squared sphere error $B\in[D_*,0.1535]$, the least possible worst-case circle error is exactly $1/2$.** The left endpoint
$$
 D_* = 1-1/(\tan^2(\pi/5)+2\tan(\pi/5)\tan(2\pi/15))
      =0.148805190622614\ldots
$$
is sharp. Below it every feasible seven-bit design has circle error at least $\sin^2(33\pi/128)>0.5245$. The right endpoint is a certified extent of this interval. It need not be the last budget giving $1/2$.

This is a charged vector-code example for [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10). The geometric input at 32 sites is [Eriksson, Theorem 1](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/ARR-2026-18YK5FEZFS9CXAM0-v1.pdf). The [local check](thirty-two.md) shares the paper's weighted angle argument and provides the separate 31-site exclusion at $0.1535$. See the [source and endpoint audit](../reviews/cap-prior/review.md). The question here is how these facts affect the distortion of **two** products sharing one index.

## Precheck and rate

Take $A=I_5$. The two products $A b_1,A b_2$ are unit vectors in the first two and last three coordinates, respectively. Any angle and any spatial direction can occur together. This is a model of transmitting a planar phase and a three-dimensional orientation. Check norms and support before encoding. There is no approximate subspace premise or estimated distribution. Two arbitrary population directions are essential for the worst-case converse.

An offline encoder sees **both** inputs. It sends just a common label $s$ from $M=128$ preinstalled modes. Decode the same weight matrix $U_s$ for both products. Their one-word input books each cost zero private bits. Take fixed seed words $r_1 e_1,r_2 e_3$ and block rotations $U_s\in SO(2)\times SO(3)$. In the [transform convention](../../tc-overnight/shared/theory/charged-circles.md) use $G=U_s$, quantize $AG$ exactly and replace $G^{-1}b_i$ by its seed. Radii are design constants. No scale, angles, dither or side channel accompany a message. Error is squared Euclidean distance before any clipping. The grid is the finite mode list and two singleton books. There is no overload on the stated unit source. The lower bounds allow **any** $M$ pairs of fixed real reconstructions, including varying or zero radii and off-subspace outputs. Projecting to the subspaces only helps.

If the weight must be encoded before seeing the inputs, fixed $A$ leaves one usable label and zero private bits. Each task then has least worst-case loss 1 by the zero word. The seven-bit trade requires joint selection.

## Sharp threshold

At loss $D<1$, a nonzero word of norm $r$ covers only unit targets with angular cosine at least
$$
 (1+r^2-D)/(2r)=\sqrt{1-D}+(r-\sqrt{1-D})^2/(2r).
$$
Thus radius $\sqrt{1-D}$ maximizes coverage in **every** direction, and a zero word covers nothing. For $D\ge1$ use the zero word. Negative tolerances are impossible.

Let $q(B)$ be the least number of sphere words whose closed balls of squared radius $B$ cover the unit sphere, infinity if there is no finite cover. For $0\le B<1$ this is the congruent-cap number at height $\sqrt{1-B}$. For $B\ge1$ it is 1. For **every** angle, at least $q(B)$ labels must meet the circle tolerance, since the corresponding sphere words must cover every second input. If $q(B)>M$ the demand is infeasible at any circle loss. Otherwise circle loss 1 suffices.

At $D<1$ one circle word covers a fraction at most $g=\arcsin(\sqrt D)/\pi$ of a turn. Integrating the number of usable labels over the angle gives $Mg\ge q(B)$. Therefore

* If $M/2\le q(B)\le M$, the answer is 1.
* If $q(B)<M/2$, the answer is at least $\sin^2(\pi q(B)/M)$. Equality holds whenever $q(B)$ divides $M$. Pair a minimum sphere cover with $M/q(B)$ equally spaced circle directions of radius $\cos(\pi q(B)/M)$ and use all products of these two lists.
* Equivalently for any integer $k\ge3$, achieving circle loss at most $\sin^2(\pi/k)$ requires and suffices to have $kq(B)$ labels. This gives the minimum fixed field length $\lceil\log_2(kq(B))\rceil$ when the demand is feasible.

On the stated interval, $q(B)=32$. Scale the 12 unit vertices of a regular icosahedron and its 20 normalized face centers by $\sqrt{1-D_*}$. Use the four compass points scaled by $1/\sqrt2$ on the circle. The $4\cdot32$ paired outputs give the guarantee with one **fixed** decoder across the interval. Six bits leave circle loss 1. Reducing $B$ below $D_*$ needs at least 33 labels at every angle, hence at least 132 labels to keep the first loss at $1/2$. When $B\ge1$, all 128 labels can serve the circle and the optimum drops to $\sin^2(\pi/128)$. When $B=0$, no finite list covers all sphere targets.

The construction costs 4 plus 32 inner products and two maximum searches for an encoder using a factorized table, with the smaller index resolving ties. The decoder can store just the directions and radii, and form two vectors by lookup. Storing full matrices is unnecessary. Count table provisioning, unit and support checks, comparisons and arithmetic separately from coded bits. Exact endpoints assume exact comparisons or verified bounds. No measured speedup or trained-weight coverage is implied.

## Which invariant fills in the remaining budgets?

The integer $q(B)$ alone enters the division cases. For other field sizes we can characterize **every** budget by finite overlapping cover tests. The following applies to any compact second source with fixed second reconstructions and a common loss budget. It also works for the sphere with the fixed optimal radius from the cosine identity.

For each reduced fraction $p/d$ with $0<p/d<1/2$ and $d\le M$, test whether $M$ second words, allowing repetition, can be assigned to $d$ cyclic slots, allowing empty slots, so that **every $p$ consecutive slots cover the entire second source**. Use the least feasible fraction $g_0$. The optimum is $\sin^2(\pi g_0)$, attained. If there is no feasible fraction, return 1 provided the entire list can cover the second source, and infeasible otherwise.

For sufficiency place the start of each associated circle arc at its slot divided by $d$. An arc of length $p/d$ is realized by its midpoint direction scaled by $\cos(\pi p/d)$. Every angle is covered by all arcs from some $p$ consecutive slots, including at endpoints.

For necessity, start from any feasible tolerance below 1. Enlarge all circle arcs to equal length $g$ as above, with arbitrary centers for any empty arcs. Sort starts $x_1,\ldots,x_M$ in a lift of one turn, allowing ties. Each second target specifies a nonempty subset of labels compatible with it. Keep the finitely many distinct subsets. Within each, the circular distance from each start to the next must be at most $g$. Even a singleton needs its wrap gap included. Encode this as
$$
 x_j-x_i\le g-w_{ij},
$$
where $w_{ij}=1$ for the last-to-first gap and 0 otherwise. Also encode the order by $x_i-x_{i+1}\le0$ for $i<M$ and $x_M-x_1\le1$.

View each inequality $x_j-x_i\le a$ as an edge $i\to j$ of cost $a$. They are feasible exactly when every simple cycle has nonnegative cost. Summing proves necessity. For sufficiency take shortest-path distances from a new source with zero edges to all vertices. Any cycle cost is $ag-b$ with integers $0\le a\le M$ on simple cycles. Those with $a=0$ impose no condition since the original placement was feasible. The least permitted length is the largest $b/a$ for $a>0$. It is positive because going around even one compatible subset gives a constraint $|S|g\ge1$. At this rational length $p/d\le g$, scaled distances in units of $1/d$ are integral. Reduce the starts modulo one turn. Equal starts, including coincident endpoints of the lift, cause no problem. Looking just inside each slot now proves the consecutive-cover condition. This establishes the formula without a discretization error.

At a rational or real-algebraic sphere budget the tests can, in principle, use real polynomial quantifier elimination. Enumerate assignments to slots. Existentially choose unit site directions and require for every unit target and every window that one listed dot product reaches the stated algebraic height. The all-label test handles feasibility. An attaining list can be extracted from a satisfying assignment. This is an expensive design procedure. The plateau above uses an explicit construction and an independently checkable certificate instead.

### Reserving one seven-bit value

At $B=D_*$ reserve one label, leaving $M=127$. Averaging would allow $g=32/127$. In fact $g\ge31/123>32/127$, so the first loss is at least $0.506385\ldots$ instead of the weaker $0.506184\ldots$. This lower bound need not be sharp.

If equality in averaging held, the slot conclusion would force $p=32,d=127$, since there is no smaller feasible fraction. Every 32-slot window must contain exactly 32 labels by averaging the counts. Taking successive differences shows slot counts are 32-periodic modulo 127, hence all equal to 1. By the equality configuration in [Eriksson, Theorem 1](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/), the 32 unit sites in every such window sum to zero. Subtract adjacent sums. Each site must repeat 32 slots later, which by coprimality makes them all the same. This cannot cover the sphere. Finally $31\cdot127-32\cdot123=1$. Any fraction strictly between those two would have denominator at least $127+123$, by adding its two strict integer cross-product gaps after multiplying by 123 and 127 respectively. The slot bound excludes it.

This is one way the geometry of shared finite-rate coding affects a budget even after counting the minimum number of words for each task in isolation. The [two-circle formula](../../tc-overnight/shared/theory/charged-circles.md) has its own overlapping construction. No universal invariant for all of OP4 follows from either source model.
