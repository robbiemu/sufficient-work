# Minimum fixed menus on the two saved W4A8 curves

**Supported for both saved curves.** At one unit of extra aggregate first squared error, the separate stack needs 247 entries under hard budgets, 17 under expected budgets, and 18 when expected service can install only exposed vertices. The fused counts are 248, 17 and 17. All 30 registered counts, their address widths and their byte totals reproduced. Seventeen separate configurations cost 3,319,618,560 bytes without storage sharing and require five address bits. The reviewed manifest has SHA-256 `ceb051d2256db03f380e329cc8263789bbcc653fa7cdb5e38d7b6480410a9685`. This is an internal OpenAI Codex review using the GPT-6 family. The exact model variant and thinking setting were unavailable. [Submitted bundle](../../fixed-menu/SHA256SUMS)

## Why the minima hold

Dominated configurations can be replaced by an efficient one in either contract. In the hard model, rows affordable at a breakpoint and within the allowed first loss occupy a contiguous interval of row indices. Starting at the final breakpoint, install the earliest row in its interval, then move to the row immediately preceding that installation. The successive witness intervals are disjoint. This reverse scan matches the submitted forward scan, including equality at the allowance.

For expected service, let $G(\lambda)=\min_i(a_i+\lambda b_i)$. A full minimizer at a nonnegative price supplies a feasible second ceiling $b_i$. Any qualifying menu must have a distribution there with first loss at most $a_i+\epsilon$. At least one of its entries must then cost at most $G(\lambda)+\epsilon$ at this price. Conversely, coverage of all prices forces a minimum-second entry since the menu is finite. At any feasible ceiling $B$, take a supporting price of the selected lower hull, including zero on its constant tail. Its height is the selected price minimum less $\lambda B$, bounded above by $G(\lambda)+\epsilon-\lambda B$. The full optimum is at least $G(\lambda)-\lambda B$. These arguments require the second ceiling in expectation and a fixed conditional cost pair per entry.

For an entry shifted down by $\epsilon$, the sign of the difference between successive secant ratios on either side equals the sign of the intervening hull edge's extended height at the entry minus its shifted height. At that coordinate the extensions increase along the hull on the left and decrease on the right. This gives the claimed minimum and maximum, including ties. In the submitted price certificate, every interval containing a mark started by the preceding reach. All such intervals expire by the new reach, before the following mark. The first mark is zero.

The independent check tests candidate rows directly at each price. After reaching $u/v$ it moves ahead by $1/(2vW)$, where $W$ is the integer second-cost span or one for a singleton. With first costs scaled to make the allowance integral, each finite interval endpoint has reduced denominator at most $W$. The move therefore skips no new interval start. A linear scan of the earlier exposed vertices gives each eligible row's right limit. No row covers two tested prices. Interpolating the selected rows at the union of full and selected breakpoints certifies feasibility on every segment and the tail. [Replay](check.py)

The replay also intersects the pricing half-lines directly for all 298,120 row and allowance combinations. It tests all 1,633 submitted witness prices against the actual costs and checks the reported menus at every breakpoint needed for interpolation. The hard construction uses a linear scan. The submitted hard verification pass adds a binary search per input row. The complexity bounds count arithmetic comparisons.

## Checks at the boundaries

The four rows $(0,8),(1,3),(2,2),(3,0)$ illustrate the vertex restriction. At allowance two, $(2,2)$ serves prices through three and $(0,8)$ serves the remaining prices. Among hull vertices the two mandatory endpoints leave $(5/2,3)$ uncovered. The replay also tests 476 small staircases and allowances, including one-row tables, collinearity and exact ties.

Six CLI calls at ceiling 102700 reproduced the exact mixture weights, reported losses, addresses and 168 decoded actions per option. Six more exercised the minimum-second floor, a half tick below it, and the tail. The resident lookup passed 1,134 checks covering all installed knots and midpoints at allowance one. [Transcript](check.txt)

For the four reducing planes, enumeration gives three distinct switch prices, four exposed vertices and five deterministic contact cost pairs. The extra tied contact is $(18/65,9/25)$. Between switch prices, each positive-price support has a unique cost pair. Any mixture attaining its vertex must use only modes with that pair. An exact library therefore needs one design per vertex, and adjacent whole-plane designs attain the intervening edges. This count assumes fixed designs, free transforms, shared weights, conditional product means and in-range scalar rounding. [Four-plane construction](../../axes/weighted-global/README.md) · [Weighted-support audit](../weighted-global/review.md)

The W4A8 comparison uses two known 32-column batches from Qwen2.5-0.5B, with 96 banks and one complete encoding for all 168 projections per draw. A tile's weight choice applies to both batches. Separate delivery permits private activation choices per projection, while fused delivery requires a common choice per bank. The all-budget guarantee concerns the sum of isolated product losses on these summaries. Their completeness rests on the archived bank enumeration and frontier runs. [Capture](../../../tc-overnight/reports/shared.md) · [Field charges](../../../tc-overnight/reports/fusion.md) · [Curve audit](../lookup/review.md)

The C criterion also requires accounting for building a sketch from the full inputs. Construction savings, downstream accuracy, transfer to new inputs and the general OP4 converse remain open. [C criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

## Reproduction

Run from the repository root with Python 3.11 and assertions.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/fixed-menu
s=artifacts/tc-followup/fixed-menu
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$s" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$s/check.py" | cmp - "$s/check.txt"
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
