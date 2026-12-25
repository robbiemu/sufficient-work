# When can the expected frontier replace the integer search?

This is a **post-study** consequence of the [two-recipe problem](../solver.md). It uses the already required expected curve. It adds no expansions to the capped deterministic searches. The result concerns the loss of a single deployable shared matrix.

## An exact test in both directions

Remove dominated choices. Write the crossed switches in nonincreasing order of rate $\rho_i=v_i/c_i$, where $v_i>0$ is first-loss improvement and $c_i>0$ is extra second loss. Break ties once, retaining **every** prefix, including intermediate tied steps. Let $(A_j,B_j)$ be the losses after the first $j$ switches, starting at the second-loss floor. For $B\ge B_0$ return the last prefix with $B_j\le B$.

**Theorem.** This returns the deterministic optimum at **every** feasible budget if and only if
$$
 c_1\le c_2\le\cdots\le c_r
 \quad\text{and}\quad
 v_1\ge v_2\ge\cdots\ge v_r.
$$
Thus a scan after sorting tests whether the entire prefix staircase suffices. Existence of an ordering with this property can equivalently be tested by sorting by increasing cost with decreasing gain on equal costs, then checking the gains. Equal-rate steps with unequal costs already rule it out.

**Sufficiency.** Among all subsets of a given cardinality $j$, the prefix simultaneously minimizes cost and maximizes gain. If it fails the budget, every subset of that size fails. If it passes, its gain is largest at that size. Positive gains make the largest passing size optimal.

**Necessity.** If $i<k$ and $c_i>c_k$, take the first $i-1$ switches plus switch $k$. Its cost lies strictly before prefix $i$ and its gain is larger than prefix $i-1$. If $i<k$ and $v_i<v_k$, take the first $k$ except switch $i$. This costs strictly less than prefix $k$ and improves strictly over prefix $k-1$. In each case use the constructed assignment's own budget. A failure gives an explicit better mask at a specified budget.

With distinct rates the prefixes are exactly the exposed vertices. Indeed a weighted objective independently takes every strictly profitable switch and can be indifferent to at most one. Thus failure of the test is equivalent to a strictly unsupported Pareto point in that setting. With ties, nonprefix points can lie on a straight edge. For example $(c,v)=(1,1),(2,2)$ misses a deterministic breakpoint in either order despite all points lying on the same line. Even two identical switches require a deterministic midpoint absent from the coalesced two-vertex curve.

**Near miss.** Switches $(2,3),(1,1)$ are in strictly decreasing rate order. The first prefix costs two. At budget one above the floor the second switch alone improves first loss by one. Replacing the first switch cost by one makes the prefix rule exact.

## If the scan fails

The prefix witness is always feasible above the floor. For $B_{j-1}\le B<B_j$ put $x=B-B_{j-1}$. The optimal deterministic first loss $D(B)$ satisfies
$$
 A_{j-1}-\rho_j x\ \le\ D(B)\ \le\ A_{j-1}.
$$
The left side is the mean optimum by the supporting-line bound. The right side is an actual mask, shared across the products. In particular, whenever all $A_j$ are positive,
$$
 0\le\frac{A_{j-1}-D(B)}{D(B)}\le\frac{v_j}{A_j}.
$$
Taking the maximum of these $r$ ratios, or zero for an empty list, gives one all-budget certificate. It is an upper bound on regret, not a measurement of realized regret. At and beyond $B_r$ the last prefix is optimal. At every prefix budget it is optimal by equality with the mean bound. With a zero terminal loss one can still use the additive certificate. For a coalesced expected curve the same inequalities hold with the full drop on each segment.

For distinct rates a little more is possible. Write $\delta_j=\min_{i\ne j} c_i|\rho_i-\rho_j|$, with empty minimum $+\infty$. Every reduced switch subset other than the two incident prefixes loses at least $\delta_j$ in the supporting objective at price $\rho_j$. In fact every wrongly switched or unswitched item other than $j$ adds its own nonnegative slack. The right prefix is infeasible on this half-open interval. Thus if $\rho_j x\le\delta_j$, the left prefix is optimal. For linear work after sorting, a lower bound on $\delta_j$ is the smallest switch cost times the nearest neighboring rate difference. [The check](../rates.py) uses that conservative version and rounds the resulting length down to cost ticks. It reports the sum of certified lengths divided by $B_r-B_0$, taking one if the entire prefix scan succeeds. This is a fraction of a cost interval, with no assumption on the distribution of user budgets. The bound is usually very small for wide row menus.

## Reuse of the saved measurements

Run `python3.11 -B shared/rates.py | diff - reports/rates.json` from `artifacts/tc-overnight`. [Exact ratios](../../reports/rates.json) come from rate sorting and checking the expected-curve digests. All rates within each measured list are distinct. In the all-budget certificate, both the masks and loss values use just that curve. This calculation does not revisit any stopped transition or inspect new calibration inputs.

* **Tiled.** 131 of 168 satisfy the scan, including 11 of the 48 with at least two switches. The 37 failures agree with the strictly unsupported cases found by [independent enumeration](../../reviews/census/README.md). The test is useful after table construction. The dimension precheck in the [plan](../../plans/shared.md) is available earlier.
* **Row.** Only three of 168 satisfy the scan. Each has no conflict. Nevertheless, the median of the per-projection all-budget bounds is 0.256% and their maximum is below 2.311%. These bounds compare a prefix to the true deterministic optimum for the **same** row policy. They do not compare two quantizers, predict downstream accuracy or guarantee any savings on inference.
* **At the two named budgets.** For every one of the 168 row tables, both the all-AbsMax and the all-clipped second losses are at least $B_r$. The prefix at $B_r$ attains the sum of the independent first-loss minima. This proves the optimum at both budgets even when the full search was capped. Against the better feasible uniform option at each of the two budgets the median first-loss reduction over all 168 is 48.951%. The distinction from the 161-table completed-search denominator in the [original replay](../../reviews/census/README.md) matters.

The following are **upper bounds rounded upward** on relative first-loss excess for every feasible second budget among the seven incomplete row searches.

| Index | Block | Map | Crossed rows | Ceiling |
|---:|---:|---|---:|---:|
| 123 | 17 | gate | 607 | 0.1570% |
| 138 | 19 | up | 595 | 0.1390% |
| 144 | 20 | gate | 594 | 0.2713% |
| 151 | 21 | gate | 628 | 0.3182% |
| 158 | 22 | gate | 630 | 0.5796% |
| 165 | 23 | gate | 798 | 0.1372% |
| 166 | 23 | up | 786 | 0.1975% |

The prefix depends on the requested budget. One fixed mask cannot in general give the same approximation at all budgets.

For example `python3.11 -B shared/budget.py 158 middle --policy row` returns the lower bound and a feasible prefix mask in physical units. A nonzero bracket leaves the exact optimum open unless a further certificate closes it. The mask costs no additional deployed recipe bits. Loading the table and checking the costs remain necessary to trust this answer.
