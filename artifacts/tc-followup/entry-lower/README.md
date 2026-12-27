# How close is a direction screen to its least possible work?

On the 104 first queries the [priority screen](../entry-direction/README.md) with a paid 90%-energy proxy used **36,677** candidate block visits. In its oracle any strategy giving only correct approvals and paying for full fallback must use at least **36,351** on these requests. The gap is 326 visits, below 0.9% of the lower bound. On 52 of the 100 good requests the prices match exactly. Four bad requests always cost full. This is a retrospective work bound on the **actual panels**, allowing a different optimal strategy for each. It leaves little room for further reductions by changing the proof of direction alone with this information. Memory access and arithmetic have different prices.

[Single changes](../plans/entry-lower.md) · [Extension](../plans/entry-refine.md) · [One-row tests](bounds.py) · [Coupled changes](conflict.py) · [Fourth depth](rank.py) · [Receipts](prices.csv) · [Counts](counts.txt)

## Contract

Use the [entry theorem](../entry-direction/theorem.md) with 64 candidates, the top 16, nonzero projected lengths, paid common depth $b$, full depth $L$, fixed tie priority, arbitrary independent tails, full validation gradient and centered cosine target $4/5$. No previous candidate measurements. Refusal costs all $64L$ visits including what was already read. Direction can be approved without naming the actual winners. The first, mean and overlapping requests use the same [inputs and cost accounting](../entry-direction/README.md#what-it-costs). The proof below uses the full panel to bound work in hindsight. The screen receives only purchased answers.

The replay requires the positive 17th score, nonzero visible sums on every tested set and room for a perpendicular hidden component. These checks concern the stored panels. A zero query increment partway through a pass is allowed if the final block has positive query energy. At equality of the query tail length and an entry threshold, a nonpositive observed dot gives an open upper endpoint, so the implementation rules out entry before applying the ellipsoid formula.

Fix an actual passing panel. Write $S$ for the proposed set and $F$ for the full winners. Let $C$ be their common outsiders. The 17th score on every panel here is positive. Scores below omit the common query norm. A valid transcript must survive changes outside its observed prefixes. In particular the [single-row obstruction](../entry-direction/theorem.md#a-lower-bound-on-this-panel) gives a vector of required depths $b_i$. Every member of $S$ must be bought fully. For $i\notin S$, compare the remaining query length to the sixteenth score among the other candidates. At a larger remaining length, or equality with a positive observed dot, row $i$ can enter and dominate both sums with opposite signs. Its first depth where that obstruction disappears is a lower bound. Sum the required depths. The completely paid case always costs full.

## Fix the minimum depth

Let $r<L$ be the shallowest depth and start each row at $\max(r,b_i)$. At least 16 finished rows must have actual score at least the query length beyond $r$. Otherwise give a shallowest row an unbounded positive query multiple, give all other unfinished rows negative scores and force the large row to enter. This row lies outside $S$. The count is a necessary condition, even if its boundary can sometimes be sharpened.

When **two** rows of $C$ are left at $r$, we can change them to obtain any common displacement after $r$ while preserving the actual winning set. Keep their known prefixes and split a required sum into two parts with large opposite components orthogonal to the remaining query. Each score tends to zero, strictly below a positive winning cut. A nonzero orthogonal vector is required here. Each remaining block space in these models has dimension at least two, also certified by [the full-rank components](../reviews/ordered-census/review.md). All tests below require that the winning cut stay positive. The [quartic test](../ordered-direction/theorem.md#one-quartic-is-enough) decides whether this freedom alone permits an adverse displacement given the fixed hidden difference. If it does, the transcript fails.

### One changed contender

With at least **three** common outsiders at $r$, test each $i\notin S$ in turn at its proposed depth $j<L$.

* If $i$ actually wins, force a negative score on it. The best outsider replaces it. Use two other common outsiders distinct from the replacement to try a bad displacement. A success forces $i$ to full depth, since exclusion remains possible until then. If $i$ already loses, the unchanged-set test handles this alternative.
* Force $i$ to win against all other actual rows. The top 15 of the rest must join it. Compare its attainable upper key, including tie priority, to the sixteenth among those other rows. For feasible entry use [the winning ellipsoid](../entry-direction/theorem.md#which-rows-could-enter) with that cutoff. The earlier one-row bound has already excluded unbounded entry here. Keep the other switched rows at their actual values. The hidden difference is fixed through $j$. After $j$ test the farthest point along the query and trial fractions $0,1/4,1/2,3/4,1$ of the squared radius along that axis. Allocate the rest along the perpendicular component of the difference center, with each sign directed away from zero. If the perpendicular component is zero the axial trial suffices for this test. Two common outsiders distinct from $i$ can absorb the common shift.
* In more detail, add to the fixed part the two terms $(\sqrt A+\sqrt x)^2+(\sqrt B+\sqrt y)^2$. Here $A,B$ are the squared axial and perpendicular lengths of the difference center beyond $j$, and $x=16R_i^2\lambda u,\ y=16R_i^2(1-u)$ for the fraction $u$ above and $\lambda=t/(t-V_i)$ in the notation of the ellipsoid. Round **down** in the cross terms. If even that lower value of the squared difference permits a strict failure, so does the true trial by monotonicity. If a boundary tie is forbidden, approach the trial by strict wins. A strict failure persists.

Whenever a trial refutes depth $j$, advance the required depth of that row and repeat. The tests are separate necessary conditions. They need never fail on the same completion.

### Two changed contenders

With **four** common outsiders left at $r$, change two unfinished nonproxy rows $i,j$. For each pattern of inclusion, keep the best $16-m$ actual scores of all other rows, where $m$ of this pair enter. The first excluded actual score among those other rows is the entering threshold. Among the original common outsiders, at most two are needed for the changes and replacements together. Indeed of the changed IDs at most two lie in $C$, and the number of replacements outside the original top set and outside the pair is bounded by the number of changed true winners. Two more common outsiders remain free.

If neither enters, test the fixed replacement set only when its cut is positive. A single entrant uses the preceding test against the new threshold. A row forced out can always take a sufficiently negative score. For two entrants the replay uses a positive threshold and tests both upper keys. An attainable unbounded entrant suffices by domination, taking the other entering vector fixed. Otherwise use the two ellipsoid centers and the two longest semiaxes. In the hidden difference let the center be $z$, the two positive axial lengths be $a,b$ including the coefficient four, and the unit query directions $u,v$. One of the two common signs gives
$$
 \|z\|^2+a^2+b^2+2ab\langle u,v\rangle+
            2|a\langle z,u\rangle+b\langle z,v\rangle|.
$$
The directions come from nested tails, so their dot is nonnegative and the numerator of their unnormalized dot is the shorter tail's squared length. The Gram calculation keeps all fixed coordinates after $r$. It rounds the terms down, subtracting one unit after a difference of two floored magnitudes when signs disagree. The displacement argument again uses two free common outsiders. Untested alternatives can only weaken the bound.

A refuted pair at depths $x,y$ gives the constraint
$$
              \text{read }i\text{ through }x+1\quad\text{or read }j\text{ through }y+1 .
$$
It excludes shallower depths too, since the same completion is then still allowed. For a forced exclusion use $L-1$ as the tested depth. A staircase search samples such constraints. No completeness of the sampling is assumed.

## Paying for the constraints

For fixed $r$, split into at most two common outsiders at $r$ and at least three. The latter supports the one-contender tests. Within it split at most three versus at least four for the pair tests. Dropping the lower requirement of three in the smaller second case is a relaxation. Use the minimum over branches.

For a proposed depth vector let the outstanding requirement be the number of extra full rows needed among those with actual score at least the remaining query length. Try every number of these completions drawn from common outsiders at $r$. Complete the cheapest eligible others. In a branch requiring at most a given number of common outsiders at $r$, advance the excess ones still there one step each. In a branch requiring a minimum number, reject a count that leaves too few. Additional voluntary completions cannot improve on this cost. This is [the count calculation](bounds.py) without the two-row constraints.

To impose the disjunctions choose a row incident to many of them. Try its current depth and every larger demanded endpoint. Between consecutive endpoints the forced purchases on other rows are unchanged, so the least price over that interval is bounded by the calculation at the lower endpoint. Propagate the other demands and repeat. On hitting the search cap use just the purchases and counts already forced. A current global minimum can cap a branch since we are minimizing. [The enumeration control](summary.py) compares the resulting minimum with all feasible depth vectors for 480 small cases and checks that early stops always give lower bounds.

**Fourth depth.** There is a stronger way to handle the branch with few shallow rows. This time let $r$ be the fourth smallest depth in $C$. For the proof alone, advance every shallower row to $r$ using the actual panel. The extended transcript is still sufficient. At least four common outsiders now attain $r$, so the pair bound applies if $r<L$. When $r=L$ the extended cost is full.

Give back the artificial work. Among the common outsiders at most three were advanced. For each row still allowed to be at $r$, the extra cost is at most $(r-b_i)_+$. Subtract the three largest such credits in $C$ and every possible one outside $C$. A row required beyond $r$ could never have been one of those advanced. Apply these credits also at the count and branch bounds, before minimizing. Increasing a depth cannot increase the available credits. Minimize over $r$ and then take the larger of the two proved prices on **each** panel.

## Results and limits

| Proxy, requests | Initial | One changed contender | Pair | Fourth depth | Combined | Refined screen | Direct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Readout, first 104 | 46,320 | 46,442 | 46,454 | 46,454 | 46,454 | 46,472 | 47,616 |
| Deeper, first 104 | 35,568 | 36,062 | 36,247 | 36,351 | 36,351 | 36,677 | 47,616 |
| Readout, mean 104 | 47,232 | 47,282 | 47,298 | 47,298 | 47,298 | 47,302 | 47,616 |
| Deeper, mean 104 | 32,305 | 32,925 | 33,116 | 33,232 | 33,232 | 33,675 | 47,616 |
| Readout, all 1,560 | 705,275 | 706,277 | 706,415 | 706,536 | 706,536 | 706,765 | 714,240 |
| Deeper, all 1,560 | 508,502 | 518,637 | 521,369 | 523,167 | 523,186 | 529,529 | 714,240 |

The [refinement](../entry-local/README.md) uses the same paid query and candidate information. On `challenge0-text` the initial 240 visits become 241 after single changes and 242 after pairs. The procedure used 246. On `160-program0` the fourth-depth argument raises 574 to 615, compared with 634 paid. On `openbook0-letter` even the better lower bound is 150 against 173. The two strategies have no proven ordering on every new input beyond their specific guarantees. The `best_seen` column in the receipts also allows the breadth path in hindsight. None of these work bounds restricts an oracle offering more observations, measured runtime or the quality of training after selection.

The cap of 500 expanded nodes cut off three branches in the ordinary pair bound and 19 in the fourth-depth version over all overlapping requests. None were cut off on the first requests. Searching for adverse changes is additional offline checking. Possible further gains include larger simultaneous changes or a certificate that proves sufficiency for every remaining case.

## Reproduction

Use Python 3.11 at the repository root with assertions enabled. The paired log fields give the tested depth, count branches and lower estimates, with `s` for a skipped higher price and `t` for a failed unchanged-set test. The script checks the bound separately against each recorded procedure by comparison to their lesser cost. Append `0` to the first Python invocation for only the first queries.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/entry-lower
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/summary.py" | cmp - "$d/counts.txt"
~~~
