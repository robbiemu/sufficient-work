# How many stored configurations serve every budget?

For the [96 fixed activation banks](../frontier/README.md), suppose we know both workloads when we install a table, then learn the second error ceiling. Require at most **one extra unit of total first squared error** over the optimum at every feasible ceiling. For the separate stack, deterministic service requires exactly **247 configurations**. If the ceiling instead holds in expectation and we compete with the unrestricted expected optimum, exactly **17** suffice. Restricting the choice to vertices of the lower convex hull would require **18**.

This is a retrospective test on the completed, exact cost summaries. [Plan](../plans/fixed-menu.md) · [Solver](check.py) · [Counts and bytes](check.txt) · [Query](query.py)

## What the table must do

Keep the [original physical words, side information and reachability conditions](../../tc-overnight/reports/fusion.md). A configuration is a complete fixed W4A8 encoding for the two known batches on all 168 projections, with one choice per 64-row weight tile reused across the two batches. Separate permits each consumer its own activation pair. Fused requires the same pair and transform across all consumers in a bank. Both use **sums of isolated losses** with no propagation through later layers. A table contains deterministic configurations. No other encoding can be formed by splicing parts of different entries. Select a single address on each use.

Write a candidate's costs as $(b_i,a_i)$ in second, first order. Drop dominated points, breaking ties by the archived tag. Every discarded configuration can be replaced by one no worse in both coordinates. The remaining sequence has strictly increasing $b_i$ and decreasing $a_i$. Given any second ceiling $B$, the hard optimum is the last affordable point. The optimum with randomization is the lower convex interpolation with the final value continued horizontally. At a ceiling below $b_0$ both services report infeasibility. The installed table must preserve the feasibility floor and meet the same ceiling. Its first loss may exceed the corresponding optimum by at most $\epsilon\ge0$. For the expected contract a draw can exceed $B$.

## A minimum table in both contracts

**Hard ceilings.** Install the first point. Scan to the first point whose first loss is more than $\epsilon$ below the last installed one and install it. Repeat. This works on every left-closed plateau and the tail. At the budgets selected by the scan no configuration can serve two of them. A configuration affordable at the earlier one has first loss at least its optimum, more than the allowance at the later one. These budgets certify minimality.

**Expected ceilings.** Price a unit of second loss at $\lambda\ge0$ and put $G(\lambda)=\min_i(a_i+\lambda b_i)$. A table $S$ works exactly if
$$
   \bigcup_{i\in S} I_i=[0,\infty),\qquad
   I_i=\{\lambda\ge0:a_i+\lambda b_i\le G(\lambda)+\epsilon\}.
$$
Indeed at a price take a minimizing configuration of the full list. At its second cost the table must supply a distribution with weighted loss at most $G(\lambda)+\epsilon$, so some installed configuration has that property. Conversely coverage at arbitrarily high prices forces an entry of minimum second cost. The expected frontier of the table at $B$ is $\sup_{\lambda\ge0}(\min_{i\in S}(a_i+\lambda b_i)-\lambda B)$. On each declining edge use its supporting price, and use zero on the tail. Thus the cover gives the desired bound. Two adjacent vertices of the selected hull implement the response.

Each interval is closed, possibly empty or unbounded. Compare $a_i-\epsilon+\lambda b_i$ to every full hull vertex $a_j+\lambda b_j$. Intersect the half-lines. The left endpoint is the largest of zero and $(a_i-\epsilon-a_j)/(b_j-b_i)$ over $b_j>b_i$. The right endpoint is the smallest $(a_j-a_i+\epsilon)/(b_i-b_j)$ over $b_j<b_i$, or infinity if none. With equal cost the inequality holds by pruning. Along either ordered side the two neighboring ratios exchange order when the extension of that hull edge passes the shifted point $(b_i,a_i-\epsilon)$. These extensions evaluated at $b_i$ decrease as the edge moves away on one side, since consecutive slopes increase. This gives one peak for the left endpoint and one valley for the right. Binary search with integer cross products suffices.

Start at zero. Among intervals starting no later than the current reach, take one extending farthest right. Continue until infinity. For the first step mark zero. On subsequent steps mark a price strictly above the old reach and below the next interval start strictly greater than that reach, or one unit above the reach if there is none. Any interval covering this mark started by the old reach. It ends no later than the new reach. Thus no candidate covers two marks. These prices give a matching lower bound, even allowing arbitrary distributions on stored entries.

With $n$ supplied efficient points this needs $O(n)$ work for hard service and $O(n\log n)$ comparisons for expected service including sorting, with $O(n)$ auxiliary storage. The checker also checks the marked prices against all intervals and the selected interpolation against **all original points**. It suffices to check the vertices since the selected interpolant is convex and nonincreasing. The tests independently exhaust smaller subsets on 2,016 synthetic instances.

## Why an unused point can save storage

Take $(0,8),(1,3),(2,2),(3,0)$. At second cost two the hull gives $3/2$. No nonnegative weighted sum is minimized by $(2,2)$. At allowance two that point covers prices $[0,3]$ and $(0,8)$ covers $[3,\infty)$. Together they suffice. Using just the hull vertices, the first and last are forced by the two extreme budgets and leave the price interval $(5/2,3)$ uncovered. All three vertices are needed. This is an obstruction to restricting a compact table to individually supported answers. It gives no improvement over the full expected optimum itself.

## All registered tolerances

Each cell gives the **minimum number of entries**. The last column per policy allows expected service but restricts installation to full hull vertices. The two policies have different physical payloads and different optimum curves.

| Extra first loss | Separate hard | Separate expected | Only vertices | Fused hard | Fused expected | Only vertices |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 29,974 | 222 | 222 | 29,650 | 222 | 222 |
| .01 | 12,348 | 111 | 111 | 12,447 | 117 | 117 |
| .1 | 2,010 | 49 | 50 | 1,999 | 49 | 49 |
| 1 | 247 | 17 | 18 | 248 | 17 | 17 |
| 10 | 26 | 5 | 6 | 26 | 6 | 6 |

The [prior checks](../reviews/lookup/review.md) cover the input tables and exact tags. The trial uses the two complete tables and every feasible second budget. It says nothing about the frequency of these budgets or the results on new activations. The tolerance is absolute in the aggregate squared-error units. There is no corresponding guarantee on downstream accuracy.

**Charge the library.** In a deployment storing complete physical words without deduplication, pay 195,271,680 bytes per separate entry and 191,133,696 per fused entry. Thus 17 separate entries already cost 3,319,618,560 bytes. One request addresses one of $M$ stored entries with $\lceil\log_2 M\rceil$ fixed bits, five for 17. If the receiver lacks the table, sending a selected word still incurs its full field charge. Counts are exact under the no-splicing contract. These byte counts do not bound compression. The replay stores tags and costs, without allocating that physical library. Producing the loss tables and field words, indexing and storing costs, checking integrity, lookup, sampling and evaluation all have separate costs. A resident sorted table can use binary search and a single rational mixing probability. No inference timing or construction saving is claimed.

For a [known pair of reducing planes or a larger direct sum](../axes/weighted-global/README.md), the same reasoning at zero allowance also counts the necessary fixed designs. There is one more vertex than distinct positive switch ratios among planes of positive angular cost. Each exposed vertex requires its own conditional loss pair, and installing the whole-plane assignments suffices. Thus a one-bit choice between **retuned** neighbors and a fixed table for all budgets have different address requirements. In the four-plane example there are three distinct ratios, so four entries are necessary and sufficient. [Two-entry obstruction](../reviews/mode-width/review.md)

## Reproduce or use

From the repository root with Python 3.11 and assertions, the second query below selects two configurations. Each option reports a mass and the projection, activation pair and weight mask for all 168 projections. The command rebuilds the small table from the optimized curves on each call. The listed rows use the original integer ticks of $2^{-160}$ and hexadecimal tag.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/fixed-menu
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$d/check.py" --list separate 1 mean
python3.11 -B "$d/query.py" separate 1 hard 102700
python3.11 -B "$d/query.py" separate 1 mean 102700
~~~

The minimum for a specified allowance and the inverse question for a fixed address size are related by monotone feasibility. The least allowance at a given positive entry cap can be found by exact search over finite candidate tables. For an efficient implementation of the inverse problem, can one exploit the geometry of the price intervals and avoid repeated table construction?
