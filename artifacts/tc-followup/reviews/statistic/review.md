# Review of the conditional 57-inversion pilot

**Supported and reproduced.** Fix a simple graph on 64 vertices with at
least 505 edges before drawing a uniform 32-set. If six vertices are
universal or seven touch at least 411 **distinct** edges, the probability
of inducing at most 57 edges is bounded by
$674801/13496250=1/20-23/26992500$.
This internal Codex review covers the [main proof](../../pilot/statistic/research.md),
[seven-row proof](../../pilot/statistic/seven.md) and
[extension](../../pilot/statistic/extension.md) at the [pinned hashes](inputs.sha256).

## Six universal vertices

Trimming to 505 can preserve every designated incidence since even seven
rows touch at most 420 pairs. The pass event can only grow. Six universal
rows touch 363 edges. A remaining degree of 48 adds 48 distinct edges,
so the separate six-row calculation needs only degrees through 47.
I used the [reviewed deletion bounds](../../../tc-overnight/reviews/pilot57/review.md)
for simple graphs, checking their hashes and applicability here without
repeating those older searches. After removing the six rows, deleting up
to three more must leave at least 32 edges and up to six must leave at
least three, or an older bound already suffices.

I checked the interval splits and the caps on prefix sums. The maximum
feasible prefix sums from the intervals and total alone are attained
simultaneously by filling from the largest degrees. Their successive
differences therefore maximize the sum of squares. At 3419 the Cantelli
bound is $28684835649/65055850945<4411/10000$. Dividing the three
integer totals by four keeps its cross products below $3.70\cdot10^{37}<2^{127}$.

For each proposed tangent point $a$, put $u=26+a$ if $a\le0$ and
$u=26+\max(a,t)$ otherwise. The charge after tangent substitution equals
$(R-u)^2+t^2\mathbf1_{a\le0}$. This directly covers every pass by at
least $t^2$. The [second calculation](audit.hpp) uses this square and
counts samples containing each prescribed pair. It retains the proposed
prices. To bound a fixed mass $m$ at costs $c_i$, try each cost as a
threshold $p$ and add $pm$ to the separate interval maxima of
$(c_i-p)x_i$. This reproduced the exact integer numerator at all 13,112
certified leaves. All 10,010 exclusions passed a second screen. Counting
degree histograms by stars and bars agreed before and after splitting.

## Seven marked vertices

For up to three missing pairs, two marks force at least 58 edges.
Counting equal neighbor totals via the 26 omitted vertices confirmed all
23,954 collision inequalities. The [rational checks](check.py) used one
graph of each of the 20 types through four edges. Direct edge-subset
counts and interpolation in the stated statistics times powers of the
edge count gave the same 11 coefficients for all 47 quartics. This
works because every multilinear monomial through degree four uses at most
eight vertices. The cycle bound counts four distinct paths per cycle.
The sign $a_L<0$ requires an upper bound on $L$. Since $\delta\ge0$
and $x_i(x_i+1)\ge0$, the edge sum of the product penalty can extend to
all pairs. The triangle correction is linear since $W\ge0$ throughout.
The largest risk bound through three missing pairs is $4113686817047/82343477056500$.

With four missing pairs, take IDs in increasing order and start the second
order with $63,\ldots,58,0,1,2,3,57,4,\ldots,29$. Reverse successive
blocks of 13, 5 and 2 on the remaining IDs and append the rest unchanged.
There are $416+78+10+1=505$ inversions. IDs 0 through 29 together with
57 and 58 induce exactly $61-4=57$.

The extension accounts for such passes. Extending the smaller sample
within missing-neighbor classes is uniform by permutation symmetry.
Deleting a maximum-degree vertex of degree $r$ and its neighbors loses
at most $r+r(r-1)$ edges. The exclusion recursion applies the deletion
thresholds through the second and fifth ordinary deletions. In the
one-mark calculation the retained neighbor sizes are lower bounds, the
overlap and covariance terms are upper bounds, and both alternatives
use the same successive degrees. Reusing those conditional estimates
and optimizing the missing marked pairs by dynamic programming gave the
same maximum $6844964983669090484/137384293115594188125$ at five missing
pairs. The [component counter](../../../tc-overnight/reviews/pilot57/check.py)
also reproduced both strict examples. [Check results](check.txt)

## Scope and replay

For fixed total rankings with consistent tie priority, 505 is the first
count with Kendall $\tau<1/2$. The hypotheses concern the population.
Risk is per fixed bad panel. The unrestricted cutoff at 57 and sharpness
on these two classes remain open here. In the [58 obstruction](../../../tc-overnight/t/theory/pilot-cover.md)
the nine special vertices form a clique with degrees 61 once and 60
eight times. Seven of them touch at most $61+6\cdot60-21=400$ edges.
Including an ordinary vertex drops the degree sum to at most 370.

The [pre-ranking pilot](../../../tc-overnight/t/theory/prehead.md)
uses 32 probes. Approval saves 32 full scores with reuse and fallback
uses all 64. This gives no deterministic individual cutoff certificate
for [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
The [registered cutoff](../../../tc-overnight/plans/selection-supplement.md) stays 48.

Run from the repository root with Python 3.11.15 and Apple Clang 21.0.0.
All four source transcripts matched byte for byte. Both C++ runs passed
undefined behavior sanitization.

~~~sh
sh artifacts/tc-followup/reviews/statistic/replay.sh
(cd artifacts/tc-followup/reviews/statistic && shasum -a 256 -c SHA256SUMS)
~~~
