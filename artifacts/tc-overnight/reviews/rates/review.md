# Independent review of the two-recipe prefix certificates

**Verdict.** The [prefix theorem](../../shared/theory/rates.md), all seven 0.58% guarantees and both row baseline optima on all 168 projections hold under the [registered fixed-activation model](../../plans/shared.md), conditional on the archived integer costs. No deterministic search was resumed. The bound concerns the first loss relative to the optimal deterministic **row** loss at the same second-loss budget.

**Select the mask after setting the budget.** Each mask supplies one matrix for both products. A fixed mask feasible even at $B_0$ incurs at least $A_0$ on the first product. At $B_r$ the optimum is $A_r$. In every capped case $A_0/A_r-1$ exceeds 5%. This rules out a single fixed mask meeting the 0.58% guarantee simultaneously at all budgets.

## Proof checks and boundaries

The [solver](../../shared/solver.md) needs separable output losses and independent menus. The same continuation extends a dominating partial assignment, so exact pruning preserves coverage. Summing two output errors before squaring would add a cross term. The binary reduction fixes one representative of each equal-cost choice and discards dominated alternatives. Joint randomization gives the fractional relaxation by switch marginals. Conversely independent switches realize any marginals in a single common draw. Mixing two adjacent prefix masks suffices to realize the optimal mean losses, even though the larger mask can exceed the realized budget.

For a fixed order with every cost and gain positive, two adjacent switches suffice to witness failure of the all-budget prefix rule. After the preceding prefix, if the later item is cheaper, its cost permits a gain before the earlier item fits. If the later item gains more, its cost excludes taking both and it beats either available prefix. In the absence of either inversion, the first $j$ items minimize cost and maximize gain among all size-$j$ selections. The largest feasible cardinality then gives the optimum. This argument requires no distinct-rate hypothesis.

For example, with $(c,v)=(2,3),(1,1)$ the second item alone wins at extra budget one. It lies below the segment in gain coordinates. With $(1,1),(2,2)$ a missing prefix optimum can instead lie on the segment. Coalescing two copies of $(1,1)$ would hide the exact optimum at one despite the uncoalesced prefix test succeeding. The checker exercises all 81 ordered pairs of positive switches with costs and gains in $\{1,2,3\}$.

For $B_{j-1}\le B<B_j$, price $\rho_j$ gives
$$
D(B)\ge A_{j-1}-\rho_j(B-B_{j-1})\ge A_j .
$$
The left mask is feasible. With $A_j>0$ its relative excess is at most $A_{j-1}/A_j-1$. A zero terminal loss leaves only the additive argument on that last interval. For distinct rates every other **reduced switch subset** except the two incident prefixes makes at least one wrong choice costing $c_i|\rho_i-\rho_j|$ with $i\ne j$. This slack statement would fail for unreduced duplicate masks. The nearest neighboring rate gap times the global smallest cost yields a valid lower bound on the slack. Rounding each certified width down and capping it at the interval length is conservative. The resulting fraction measures length, without a probability model for budgets.

## Replay of the saved costs

The [checker](check.py) starts at the sum of separate first-loss minima, breaks ties toward smaller second loss and undoes switches in order of increasing rate. This reverses the construction used in the measured implementation. All 336 curves had distinct rates within each list, positive terminal loss and matching digests including masks. All per-projection fields and summary values in [rates.json](../../reports/rates.json) matched. The checker uses the production CLI only to test its midpoint answer at position 158.

* Of 168 tiled tables, 131 pass the exact test, including 11 of the 48 with multiple switches. On the other 37, all 158 extra points in the saved staircases sit strictly above their expected chords. This checks the masks and chord gaps against saved curves. The [earlier census](../census/README.md) supplies the independent exhaustive completeness check.
* Only three row tables pass, each with zero switches. The median and largest all-budget bounds across the 168 are 0.255527% and 2.310727%. These are upper bounds. For the seven work stops the largest is approximately 0.579581392% at position 158, switch 35 counting from one. The [output](check.txt) gives exact fractions and upward ceilings for each. All seven proposed next expansions would exceed the shared work allowance while meeting the resident allowance.
* At position 158 the midpoint is about 966.737711502. Evaluating the returned mask and minimizing the weighted objective independently in every row gives the outward interval $[994.63495,994.66066]$. Even the full minimum slack test is inconclusive here. The deterministic interior remains unresolved.
* At each named row budget, $B_r$ fits and its mask simultaneously realizes every first-loss minimum. Both comparisons improve strictly on all 168 projections, including all seven stops. Median gains are 58.996% against AbsMax and 48.985% against clipping at their own budgets. The median against the better feasible uniform choice is 48.951% at each budget.
* Tiled baseline summaries in [rates.json](../../reports/rates.json) cover just the 167 AbsMax and 164 clipping budgets admitting the unconstrained floor. Scanning the saved staircases for all 168 reproduces the [full report](../../reports/shared.md) medians of 23.010% and 2.112% against the named recipes, and 1.927% and 1.943% against the better feasible uniform choices. Each projection counts once, including ties.

## Accounting and scope

The 16-tile precheck allows at most $2^{17}-2$ merge visits plus $2^{17}-1$ control charges and at most $3\cdot2^{16}+81$ frontier slots for the control. The row search receives the remaining allowance. The logs sum to 1,464,996,100 visits, of which 2,359,560 cover 1,179,840 control assignments on the same 120 small tables. Archive sizes and both logical payload totals agree. The 329.578 seconds of projection intervals include 45.045 seconds of table construction and 275.519 seconds for both policies and controls. Setup and capture are separate. Capture took 24.682 seconds including 20.782 for forward passes alone. Both recipe timers share the reference and activation work. Pruning is fused into the merge timer.

The expected-curve certificates are a post-study consequence of the binary menu. The [question criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also asks about other encoders, transforms and couplings, which remain outside this result. The review establishes no priority claim or inference speedup. I checked saved costs, code and logs without loading model inputs, repeating timed runs, rebuilding deterministic row frontiers or independently replaying Lean. Large row counts and timings remain logged measurements. The baseline conclusions use direct minima and feasible masks independently of those counts.

## Reproduce

Python 3.11.15 with assertions enabled and the standard library sufficed. From `artifacts/tc-overnight` run

~~~sh
set -eo pipefail
R=reviews/rates
(cd "$R" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$R/INPUTS.sha256"
python3.11 -B shared/rates.py | diff - reports/rates.json
python3.11 -B "$R/check.py" | diff - "$R/check.txt"
~~~

The [input manifest](INPUTS.sha256) binds the reviewed files and all three receipt logs. Each receipt binds the compressed table for its position. Both diffs were empty.
