# Independent check of the row midpoint certificates

**Verdict.** The [revised report](../../reports/midpoint.md) is supported on the 168 saved binary row tables. I checked 1,008 named requests, including 168 infeasibilities and 840 optima. The midpoint proofs match 161 previously logged deterministic answers and supply the seven missing ones at 123, 138, 144, 151, 158, 165 and 166. Every one of those seven requires a deterministic optimum that no unrestricted weighted sum with positive first weight and nonnegative second weight can attain.

The result is conditional on the costs, common W4A8 arithmetic and calibration assumptions in the [quantizer](../quant/review.md) and [census](../census/README.md) checks. This addresses a fixed binary clipping policy within [the broader finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It leaves seven complete deterministic row curves unknown. It does not imply an inference speedup, a result on independent tasks or a converse for other codebooks and transforms.

## Reproduce

Use Python 3.11 with assertions enabled from `artifacts/tc-overnight`. I used 3.11.15 and the standard library. All four diffs were empty. [Input pins](inputs.sha256) cover the revised report, plans, replay code, measurement code, original logs and tree log. The logs bind every compressed table and proof receipt. The replay requires no model data or remote service.

```sh
set -eo pipefail
d=reviews/price-tree
shasum -a 256 -c "$d/inputs.sha256"
python3.11 -B shared/test_price_tree.py | diff -u shared/test_price_tree.txt -
python3.11 -B shared/mid_report.py | diff -u reports/midpoint.json -
python3.11 -B "$d/check.py" | diff -u "$d/expected.txt" -
python3.11 -B "$d/boundaries.py" | diff -u "$d/boundaries.txt" -
```

[check.py](check.py) imports no production module. It reads one table at a time and checks only recorded nodes. [boundaries.py](boundaries.py) separately exercises the public request function. I also ran the report's three index 158 CLI examples. I did not construct new trees on study tables, rebuild staircases or repeat the measurements.

## Why the certificates work

The checker minimizes each row independently in both lexicographic orders to get the endpoints and recovers switches from the strict disagreements. A dominated choice can be replaced without raising either loss. Both uniform budgets cover the minimum-first-loss endpoint on every table. One tick below the minimum second loss is infeasible. I compared all six named budgets and every available expected and deterministic probe against their original entries. The revised text correctly distinguishes 165 interior midpoints from the three collapsed intervals at 0, 1 and 2.

For each proof I summed the two losses directly from its mask, checked that branches fix fresh switches and partition both choices, and required that every array element has exactly one path from the root. For $m$ switches each leaf at depth $k$ covers $2^{m-k}$ assignments and the disjoint counts sum to $2^m$. The 61,866 nodes give 31,017 leaves, including 30 forced over budget, 172 at price zero and 30,815 at positive prices.

For price $v/c$, form the prefix of steeper switches and correct it for all fixed choices. If its extra cost and gain are $C,G$, the intercept in the report is $cG-vC$. At every saved positive cut the extra allowance $s$ satisfies $C\le s<C+c$. The gain bound is $G+\lfloor (s-C)v/c\rfloor$. This checks the recorded splitting switch without searching for a witness. The greatest leaf bound equals the supplied mask gain $g$ on every table. The first integer allowance that the positive-price bound does not exclude for gain $g+1$ is

$$
C+1+\left\lfloor\frac{(g+1-G)c-1}{v}\right\rfloor .
$$

I checked the inequality on both sides of this threshold. A forced infeasible leaf contributes its forced cost. A price-zero leaf cannot improve the witness. The minimum finite threshold plus the base cost matches every exclusive right endpoint. Only 0, 1 and 2 have no finite threshold.

For example, take switches of (cost, gain) equal to (2, 3) and (3, 4) with base first loss 7 and base second loss 0. At budget 3 the second switch alone gives first loss 3. Without it the best gain is 3. With it the price 3/2 bounds gain by 4. This proof certifies $3\le B<4$. The four assignments have (second, first) losses (0, 7), (2, 4), (3, 3), (5, 0). The optimum actually persists for $3\le B<5$. A proof boundary can be conservative.

The request checks at 37, 158 and 165 returned optimal at the lower endpoint and half a tick inside the upper one, and unresolved half a tick below the lower endpoint and exactly at the upper one. At 0, half a tick below the collapsed endpoint was infeasible. The displayed budgets 966.737712 and 1121.511725 at 158 and 165 fall beyond the certified intervals. Both returned unresolved. The exact midpoint requests succeeded.

## Supported choices and expected loss

Every switch ratio within each table was distinct by integer cross multiplication. At a nonnegative price, the unrestricted minimizer in the reduced table takes all strictly better rates, with at most one tie. At price zero, dropping a redundant equal-first option preserves the first loss and can only reduce its second cost. Thus a feasible weighted-sum optimum would have a feasible prefix with the same first loss. The best feasible prefix matched on 21 midpoints and was strictly worse on 147. Ties would require extra care. For switches (2, 2) and (1, 1) in that order and budget 1, taking only the second is supported at price 1 despite missing the listed prefixes.

Interpolating the two adjacent prefixes gives the expected optimum. It was strictly below the deterministic value on 165 tables. That comparison alone cannot decide support. Eighteen midpoints had both a strict expectation gap and a prefix optimum.

## Accounts

The [driver](../../shared/measure_tree.py) passes reduced costs, budget, cap and guard callback to construction. The old answer enters the comparison afterward. The supplied branch labels agree with the first fractional cut, and split priorities in child-pair order respect descending bound and the node-index tie break. I checked the reported heap peaks against bounds from pending branches and the feasible prefixes. The exact heap trajectory and intermediate greedy choices were not logged. Optimality relies only on the final partition and witness.

The original tiled, exhaustive and row charges plus four visits per supplied node stay under 50,000,000 per projection. The new charge is 247,464 visits in total. The smallest remaining allowance is 12,696 at 144. Caps there and at 151 were 4,363 and 10,754 respectively, and 12,001 elsewhere. Including the tile output, metadata and row reserve, the largest reservation for actual proof size was 11,144 resident records. Even the full allowed caps fit the million-point limit. Counting scans at non-refused nodes and leaf checks separately reproduces 27,443,833 and 13,737,583 switch inspections.

The 168 receipts occupy 728,059 bytes. The logs give one 0.047253 s setup and 5.430016 s summed projection intervals. In seconds the components are read 0.505109, preparation 0.333168, search including pruning 2.624829, verification 1.735272, prior comparison 0.217134 and saving 0.014493. Preparation includes creating the reservation. Saving includes serialization, reread and hash. Peak reported RSS is 24,172 KiB. This checks receipt consistency and timer placement. It cannot independently establish launch conditions, unlogged attempts or host telemetry. The clocks exclude launch, acquisition, earlier work and offline replay. They give no like-for-like timing comparison with a full staircase solver.
