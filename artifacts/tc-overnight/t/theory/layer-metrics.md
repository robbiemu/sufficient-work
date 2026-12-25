# How many layer mixtures have to be checked?

A head scorer produces one order. The full gradient scorer may use the ordinary dot product or give different groups of parameters different weights. Even if the head is right for each group in isolation, the full score can reverse a comparison at an intermediate weight. There is nevertheless an exact reduction for **every real mixture**. Test each vertex and each two-vertex segment. No combination of three or more vertices can be the sole reason a comparison fails. The analogous result holds for alignment after the selections have been fixed.

This addresses the layer and aggregate questions in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). It is useful when comparing a bank of stored gradients across possible layer policies. It requires much more information than head-only scoring.

## What the test sees

Let $M_1,\ldots,M_h$ be positive semidefinite metrics on a common parameter space. An admissible metric is any nonzero nonnegative linear combination, up to scaling. For candidate gradients $g_i,g_j$ and a query $z$ assume their squared norms are strictly positive at every vertex. This is necessary for all vertex cosines to exist and sufficient for all mixtures. For each vertex store
$$
 (a,b,p,q)=(\langle g_i,g_i\rangle_M,\langle g_j,g_j\rangle_M,
             \langle g_i,z\rangle_M,\langle g_j,z\rangle_M).
$$
The scores use $M$ on both sides, including the norm. The query norm is common and cancels. To retain a proposed order with $i$ ahead of $j$ we need
$$
   p-q\sqrt{a/b}\ \ge 0
$$
for every mixture, with a **strict** comparison if $i$ would lose a tie by the fixed priority. This treats negative scores correctly. At a single metric the sign is equivalently that of $p|p|b-q|q|a$.

The [registered profile](../../plans/layer-profile.md) uses orthogonal groups of the actual parameters. The readout scorer treats the output copy in isolation. In the full scorer, use the single tied embedding including the input term and both input-output cross terms. Treating those signed terms as separate positive metrics would invalidate the test. The other vertices are the small parameters and the 24 transformer blocks' linear weights. For $h$ orthogonal groups the weights of mean one with every weight at least $1/2$ have vertices $(\mathbf1+h e_j)/2$. Their moments are the sum of the original moments plus $h$ times the chosen moment, up to common scaling. This set contains any positive weight schedule with largest to smallest ratio at most two. The unrestricted nonnegative family uses the original vertices.

## Two vertices suffice

**Theorem.** The proposed comparison holds throughout the metric family if and only if it holds at each vertex and on every segment joining two vertices. This includes a strict priority requirement. The same statement applies to the cosine of any two **fixed** vectors being at least a prescribed threshold, including a pair of selected means after subtracting the same full-pool mean.

**Proof.** Normalize a putative failing mixture to $b=1$. With $a/b=t^2$ fixed, its coefficients satisfy exactly the two linear constraints $\sum w_k b_k=1$ and $\sum w_k a_k=t^2$, with $w_k\ge0$. The feasible set is compact since every $b_k>0$. The comparison now tests a linear function $\sum w_k(p_k-t q_k)$. Its minimum has a minimizer supported on at most two indices. Indeed, if more are positive there is a nonzero perturbation supported there annihilating both constraints. It must have both signs. Move in a direction that does not increase the objective until one coefficient reaches zero and iterate. This preserves a failure including equality when strictness is required. Any two nonnegative coefficients can be rescaled into a segment. The converse follows by restriction.

For two fixed update vectors let $(a,b,c)$ denote their two squared norms and dot. Use the same constraints. For threshold $\tau$ the relevant linear function on this slice is $\sum w_k c_k-\tau t$. This proves the second assertion. The update vectors must be fixed across the metrics. A ranking recomputed at each metric can change which gradients enter the update. ∎

## A constant-degree test on an entire segment

For endpoint data $(a,b,p,q)$ and $(c,d,r,s)$ reorder so that $a/b\le c/d$. If the ratios agree, the comparison is linear on the segment and the endpoints suffice. Otherwise divide all sums by the second squared norm. The normalized mixtures are precisely the convex combinations of the two individually normalized endpoints, since $b,d>0$. Interpolate in the ratio $t^2$. Clearing the positive denominator $bc-ad$ gives
$$
  P(t)=(pc-ra)+(sa-qc)t+(rb-pd)t^2+(qd-sb)t^3,
  \qquad \sqrt{a/b}\le t\le\sqrt{c/d}.
$$
Check endpoint priority as above. A further failure requires an interior local minimum. For $P=A+Bt+Ct^2+Dt^3$, if $D\ne0$ and $E=C^2-3DB>0$, the only possible such point is $(-C+\sqrt E)/(3D)$. The second derivative there is positive. At it $9DP=9DA-BC-2Et$. For a quadratic check $-B/(2C)$ only when $C>0$. All membership and sign tests therefore need only comparisons of rationals or a single quadratic radical. Compare signs before squaring. An isolated tie matters when priority opposes the proposed order.

**Failure inside a segment.** Take vertices $(1,1,4,3)$ and $(9,1,1,0)$. Each favors the first candidate. Under equal weights the deciding scores up to a common factor are $5/\sqrt{10}$ and $3/\sqrt{2}$. The second wins. These are genuine gradient moments. In each two-dimensional group take the query $5e_1$, candidate one with first coordinate $p/5$ and candidate two with first coordinate $q/5$. Complete each norm using the orthogonal coordinate. As a boundary case take $(1,1,5,4)$ and $(9,1,13,4)$ with the same construction. The normalized difference is $(t-2)^2$, so it has a single interior zero. Strict and weak preservation differ.

## Alignment has a simpler equivalent test

Suppose $0<\tau\le1$. At each vertex check $c_i\ge0$ and $f_i=c_i^2-\tau^2 a_i b_i\ge0$. On vertices $i,j$ with nonnegative coefficients $u,v$ the squared inequality becomes
$$
 f_i u^2 + [2c_i c_j-\tau^2(a_i b_j+a_j b_i)]uv+ f_j v^2\ge0 .
$$
The bracket must be at least $-2\sqrt{f_i f_j}$. Sufficiency follows by completing the square. Necessity follows by balancing the two squared terms, or by taking a coefficient ratio to zero or infinity when one vanishes. This is the test implemented for $4/5$.

Alternatively there is a **single common scale** $s>0$ with
$$
   2c_i\ \ge\ \tau(s a_i+b_i/s)\quad\hbox{for every }i
$$
if and only if alignment holds across the family. One direction follows by adding the inequalities and using the arithmetic-geometric mean bound. For the other, maximize $\tau\sqrt{a b}-c$ on the compact convex hull of the triples. Its value at a maximizer is nonpositive. With $s=\sqrt{b/a}$ there, the directional derivative toward any vertex equals $\tau(s a_i+b_i/s)/2-c_i$ minus that maximum. It must be nonpositive. Each allowed scale interval is closed and bounded away from zero. Intersecting these intervals gives a linear number of comparisons. The pair test also supplies a failing vertex or pair.

**Boundary.** Each group alone gives cosine one at $(1,4,2),(4,1,2)$. Equal weights give $4/5$, the minimum by the common scale $s=1$. Replacing 4 by 9 and 2 by 3 gives $3/5$ under equal weights despite both single-group cosines remaining one. Thus a per-layer check alone can overpromise even for positive multiples.

## Rankings and cost

Given a proposed order, checking adjacent pairs suffices for identical orders. Checking every proposed top-$k$ member against every outsider is necessary and sufficient for identical sets. For partial agreement mark every pair which could disagree somewhere. The number marked bounds Kendall inversions from above at any common metric. With 64 candidates, at most 504 such pairs certify Kendall $\tau\ge1/2$ under strict tie-broken ranks.

In the bipartite graph of possible cross-boundary reversals, losing $d$ insiders requires a complete $d$-by-$d$ subgraph. Every entrant outranks every displaced member at that same metric. Maximize the smaller of the size of an insider subset and the size of the intersection of its outsider neighborhoods. This exactly finds the largest balanced complete subgraph. A maximum at most four certifies recall at least $12/16$. Both sufficient bounds can be loose because different edges can require different weights.

The scalar summaries require $O(hn)$ words for $n$ candidates. Scoring them from scratch requires the full per-group query dots and norms. For a new policy family the pair tests take $O(h^2)$ constant-degree sign tests per pair, ignoring bit cost. A complete scan uses $\binom n2$ pairs. The bipartite bound can inspect $2^k$ insider subsets using bit masks. Alignment uses the selected means' group Gram matrices and needs no pairwise candidate scan once those are available. Obtaining these matrices still requires full gradients or corresponding contractions. The [implementation](layer_math.py) uses integer multiples of common dyadic units. It reports on the given numerical summaries, not on ideal infinite-precision backpropagation. [Tests](test_layer_math.py) compare to root isolation in the original mixture coefficient and exhaustive small crossing graphs.
