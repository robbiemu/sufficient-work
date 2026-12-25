# Exact single-budget certificates for the 168 row tables

The [original census](shared.md) left seven row searches at their work cap. The [additional test](../plans/midpoint.md) now gives exact answers to **all six prespecified row requests on all 168 projections**, including those seven midpoints. Every request has either an infeasibility argument or a mask and matching converse. At **147** of the midpoints no deterministic optimum can be obtained by minimizing a nonnegative weighted sum with positive first coefficient.

For a requested budget the proof can be much smaller than a complete staircase. This study solves one previously named midpoint request per table. It is interior on 165 tables. For indices 0, 1 and 2 it coincides with both endpoints. Seven full deterministic staircases remain incomplete. The complete results for the 64-output policy and both expected policies stand separately.

[Verified answers in integer units](midpoint.json) · [Index 158 certificate and recipe](../shared/midpoints/midpoint-158.json) · [Study timings and receipt hashes](../shared/midpoints/tree01.out) · [Source tables and units](../shared/budget.py)

## Check one request

From `artifacts/tc-overnight` with Python 3.11 and assertions enabled, run

```sh
python3.11 -B shared/row_query.py 158 middle
python3.11 -B shared/row_query.py 158 below
python3.11 -B shared/row_query.py 158 absmax
```

A rational number in place of `middle` specifies the second squared Frobenius loss in physical units. The returned integer in hexadecimal has one bit per output row, numbered from zero at the low end. A one means divide the row maximum by eight, a zero by seven, with all subsequent rounding and saturation as in [the W4A8 contract](../shared/solver.md). Apply the same mask on both products. The tool checks stored proofs only. At an uncovered interior point it reports a feasible prefix and the mean lower bound. This status need not mean a full curve is missing. For previously completed curves the original [query code](../shared/budget.py) has a separate, potentially costly reconstruction option. For a new binary table and a new budget, `price_tree.solve(rows,budget,cap)` accepts nonnegative integer cost pairs and a rational budget in the same tick units. An insufficient node allowance can leave a bracket.

## Lower certificate

Start at the minimum second loss, breaking ties by first loss. Drop switches without strict first improvement. As in the [all-budget proof](../shared/solver.md), each remaining switch costs $c_i>0$ ticks and gains $v_i>0$ ticks. Sort by descending $v_i/c_i$ using rational comparisons. Write $b_0,a_0$ for the base second and first losses. Any budget $B<b_0$ is infeasible. Otherwise the extra integer budget is $s=\lfloor B\rfloor-b_0$. A tree node fixes a set $P$ of switches on, a disjoint set off and leaves $J$ free. Its two children fix **both** alternatives of one free switch. Therefore the leaves cover every choice.

A leaf can declare infeasibility when $\sum_{i\in P}c_i>s$. Otherwise for a nonnegative rational price $u/d$, $d>0$, write
$$
 H=\sum_{i\in P}(d v_i-u c_i)+\sum_{i\in J}[d v_i-u c_i]_+ .
$$
Every feasible descendant has gain at most $\lfloor (H+us)/d\rfloor$. Indeed, subtract $u$ times the cost from $d$ times the gain. Each free switch can then contribute at most its positive part. A matching feasible mask with gain $g$ proves optimality when every feasible leaf bound is at most $g$. In the proof array a branch `[i+1,j]` refers to switch $i$ in the sorted list and children $j,j+1$ in off, on order. A scalar −1 certifies infeasibility, 0 means zero price, and $-2-i$ specifies price $v_i/c_i$. Indexing is zero-based.

The same proof certifies a whole interval. To gain at least $g+1$, a positive-price leaf needs at least
$$
 \left\lceil\frac{d(g+1)-H}{u}\right\rceil
$$
extra ticks. A zero-price leaf with sufficient bound to prove the answer can never improve it. An infeasible leaf needs at least its forced cost. Add $b_0$ to the smallest such requirement to obtain the *exclusive* right endpoint. If none exists the interval is unbounded. The left endpoint is the actual second cost of the mask, inclusive. These bounds can leave a gap between proven intervals.

**How the search found the tree.** The [constructor](../shared/price_tree.py) fills the free items in order until a fractional take would be needed. The price of that switch, or zero if all fit, gives the relaxation bound. Skipping nonfitting items supplies one integral witness. Split on the first nonfitting switch in the live node with highest remaining bound and stop when the best witness suffices, or when reserving another pair would exceed the limit. The checker verifies the final partition and prices without using the search heuristic. With $r$ switches and $L$ nodes this implementation scans at most $rL$ switch positions for relaxation and at most another $rL$ for leaf inequalities, besides sorting, queue operations, bit operations and table handling. There is no small worst-case bound on $L$.

**Example.** For the two-row instance of [the solver note](../shared/solver.md) at budget 85264, the proof is `[[2,1],0,-2]`. Switches in rate order cost 5329 and 85264 and gain 262143 and 1048572 respectively. With the second switch off, the first alone can gain 262143. With the second on, no budget remains for the first. Pricing at $262143/5329$ proves the gain is at most 1048572. Mask 1 attains it. A single relaxation over both switches would strictly overstate the possible gain. [The small checks](../shared/test_price_tree.txt) include 1,937 budget and cap combinations, 147 open brackets under small allowances, and five rejected changes to certificates.

## Matched checks and work

The [measurement driver](../shared/measure_tree.py) used the same 168 hashed integer tables once, in the original order. Only costs and the budget entered the search. The original statements of completion and remaining work set the caps. The [verification pass](../shared/mid_report.py) rechecks all price inequalities, branch coverage, strict slope order, mask losses, resource limits, and the earlier answers. For the five other queries, one tick below the second floor is infeasible, the two endpoints are separately optimal, and both baseline budgets admit the absolute first minimum in every row table. At the midpoint the new certificates match all 161 previously logged values and supply the seven values shown below.

| Index | Block | Projection | Budget | Least first loss | Proof nodes | Remaining visits |
|---:|---:|---|---:|---:|---:|---:|
| 123 | 17 | Gate | 1609.870769 | 1520.822887 | 1947 | 60482 |
| 138 | 19 | Up | 1585.017152 | 1515.039363 | 803 | 159080 |
| 144 | 20 | Gate | 1635.751890 | 1546.284055 | 1189 | 12696 |
| 151 | 21 | Gate | 1237.341852 | 1222.013497 | 391 | 41454 |
| 158 | 22 | Gate | 966.737712 | 994.637696 | 1937 | 141508 |
| 165 | 23 | Gate | 1121.511725 | 1152.344251 | 1425 | 68400 |
| 166 | 23 | Up | 1052.366730 | 1064.807240 | 1569 | 44106 |

Values shown are rounded for reading. Pass `middle` or use exact fractions. The displayed budgets at 158 and 165 already lie past the certified right endpoints. At 165 the right margin from the true midpoint is only about $5.02\times10^{-8}$.

With distinct tradeoff slopes, every deterministic optimum of a weighted sum with positive first coefficient is a sorted prefix in the reduced table. This follows by taking positive priced improvements and deciding the single possible tie either way. Dominated options cannot supply a better feasible witness. The best prefix under each midpoint budget was exact on 21 tables. It was strictly worse on 147, including all seven in the table. In a separate comparison, the expected optimum was strictly better than the deterministic optimum on 165 midpoints. A difference from expected loss by itself would not prove that the deterministic witness is unsupported.

The guarded measurement took 0.047 s for logged setup and 5.430 s in the projection intervals. These include 0.505 s to read and check tables, 0.333 s of preparation, 2.625 s of search and pruning, 1.735 s checking the proofs, 0.217 s checking prior queries, and 0.014 s saving and checking receipts. The process peak was 24,172 KiB and the 168 proof receipts total 728,059 bytes. Timings include no new model work. Charge original acquisition, construction and stopped runs separately as in [the study accounts](shared.md#accounting). The clocks exclude shell startup and independent replay.

The new trees use 61,866 nodes, median 105 and maximum 2,619. Each was charged four visits inside the unused original 50-million limit per projection. The minimum remaining allowance is 12,696 visits. We also reserved four resident records per tree node plus the existing output and metadata allowance. Node accounting and switch visits are different units. There were 27,443,833 switch checks in construction and 13,737,583 in lower certificates. Every table stayed within its ceiling. This does not compare like-for-like time to a solver returning every budget, nor change the count of complete staircases.

```sh
set -o pipefail
python3.11 -B shared/test_price_tree.py | diff -u shared/test_price_tree.txt -
python3.11 -B shared/mid_report.py | diff -u reports/midpoint.json -
```
