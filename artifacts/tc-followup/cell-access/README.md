# How many losses must a calibration solver actually evaluate?

A price at **every budget** forces a solver to discover the two endpoint optima and what the other task pays there. This determines exactly which evaluations it can save in an independent-cell model. On the 168 archived Qwen projections any correct reader of this kind needs at least **71,135 of 76,032 cells**. A simple rule using only the replies it has already bought uses **71,555**, saving cells on 150 maps. In the worst case at four blocks its cost relative to the shortest certificate is at most $8/5$. Randomizing the order reduces this worst expected factor to $13/10$. Both factors are sharp on positive arrays.

[Question C](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [Plan](../plans/cell-access.md) · [Implementation](fixed.py) · [Cases](fixed.csv) · [Tests](test_fixed.py) · [Results](fixed.txt)

## Scope and precheck

Use the [fixed W4A8 experiment](../../tc-overnight/plans/shared.md). Two uses of a weight, two options per 64-output tile, 32 columns per task in $h=4$ groups of eight. Use maximum magnitude divided by 7 or 8 for a W4 row and 127 for an A8 column, nearest-even scale and code rounding with positive binary16 scale bounds, scale one on zero, saturation at $\pm7$ and $\pm127$ and identity transforms. Both tasks reuse the same weight choice. For an $m$ by $k$ weight the field budget remains $m(4k+16)+64(8k+16)$ bits. All cells use exact squared error from the original product in units of $2^{-532}$.

Check before computing losses that tiles affect disjoint output rows, the two fixed activation banks do not depend on the mask and the metric adds nonnegative terms over the rectangles. These properties follow by shape and definition for isolated Frobenius losses. Cross-output terms like $(e_1+e_2)^2$ can violate additivity. Allowing a common activation switch across tiles requires another argument. The online upper bound applies to every nonnegative array with the fixed additive structure.

The reader obtains a cell only by requesting it. Unknown cells are arbitrary nonnegative integers with no other information available. For $g$ tiles a cell is indexed by tile, task $t\in\{1,2\}$, weight option $w\in\{0,1\}$ and block $j\in\{1,\ldots,h\}$. Each request buys one entry. Once the reader stops it must answer every rational second-loss ceiling by infeasibility or the exact minimum first loss. It can also return an attaining mask. This model describes a service delivering block totals on demand. It charges neither a faster kernel for regular batches nor correlations visible to a reader with raw operands. In particular the converse allows artificial arrays with **no claim of BF16 realizability**. The [storage theorem](../reports/calibration.md#2-a-lower-bound-even-for-the-optimized-answer) uses physical BF16 inputs and a different resource.

## Exact price on each input

Work on one tile. Let $L_{tw}$ be the sum of the $h$ entries of task $t$ at weight $w$. A common minimizer $w$ has $L_{tw}\le L_{t,1-w}$ for both tasks. For such a $w$, let $r_t(w)$ be the fewest largest entries of the other choice on task $t$ whose sum reaches $L_{tw}$. Use zero if $L_{tw}=0$.

**Theorem.** The minimum possible number of paid cells on this input among readers correct on the whole class is the sum of the following prices over the tiles, even when the service omits the mask.

* With no common minimizer, pay $4h$.
* Otherwise pay $\min_w (2h+r_1(w)+r_2(w))$ over the common minimizers.

**Necessity.** The first feasible budget reveals the minimum second loss. The constant tail reveals the minimum first loss. Each is the sum of its per-tile minima. Replacing any subset of unpaid entries by zero is consistent with the transcript. Thus for every option, the paid sum on each task must already reach that task's tile minimum. This also works for a reader that chooses the next cell using everything it has seen across tiles.

Now raise all unpaid entries above the largest coordinate of every actual efficient point. No loss can decrease. The actual efficient points have to remain attainable, since their prices at their respective budgets must persist and the new feasible losses can only be higher. More explicitly, any mask giving the old first optimum at an efficient budget after the increase must have attained that same pair before it. Otherwise it would have dominated the old point or yielded a better price. This forces a completely paid realization of each efficient point. On a tile with strictly opposed preferences, minimizing task one requires one of the weights and minimizing task two requires the other. Both options must be fully paid in both tasks. On a tile with a common minimizer, every efficient point uses a common minimizer. A strictly worse choice in either coordinate could be replaced. At least one such joint choice is therefore fully paid, even at a tie. The zero argument then requires the extra $r_t$ entries on each task of the other option.

**Attainment.** Buy exactly the indicated certificate. On a tile with one fully bought option, the two inspected partial sums suffice to discard the other. On a trade tile the full table is available. Sum the remaining options and discard dominated pairs after each tile. This is exact because both prefixes have every later option available. A ceiling below the first second loss is infeasible. Otherwise the last point with second loss at most the ceiling supplies the answer and a witness. The best order can depend on the input. Each putative certificate order can be turned into a reader valid everywhere by checking the displayed inequalities and completing on any failure. This proves a pointwise minimum. The same necessity applies to zero-error randomized rules almost surely by countability of the arrays and rational requests.

## Buying the entries without hindsight

For each task run two partial sums, starting at zero. Buy the next block of the option with smaller partial sum, with fixed tie priority. Stop that task as soon as a completed option costs at most the other partial sum. Keep **all** completed options meeting the test. If the tasks have one in common, use it. Otherwise finish both options on both tasks. This always gives a valid certificate, including when some cells vanish.

For the following competitive comparison restrict the inputs being priced to strictly positive cells. The reader is still required to be correct on nonnegative arrays. On each task any strict winner is completed. As long as it is unfinished its partial sum is strictly below its total. Thus the other option is bought precisely up to the first prefix reaching the winner's total. In a tie both options must finish. Intersecting both sets of ties is important. For costs $(1,1)$ versus $(1,1)$ on task one and $(2,1)$ versus $(1,1)$ on task two, breaking the first tie in favor of the first option can cost eight cells instead of seven. This is a regression in the [control](test_fixed.py). The first implementation broke that tie early. Correcting it left the 168 saved results unchanged.

**Worst-case ratios on positive inputs.** With any fixed order the ratio is at most $2h/(h+1)$ because each $r_t\ge1$ and full work costs $2h$ per task. With uniformly shuffled block orders the best possible worst expected ratio is
$$
                 \max_{1\le r\le h}
                 \frac{h+r(h+1)/(r+1)}{h+r}.
$$
Indeed on a dominated option stop no later than the last of its $r$ largest entries, breaking equal sizes by block ID. In a random permutation their $r+1$ gaps are exchangeable, hence that last position has mean $r(h+1)/(r+1)$. Sum the per-task bounds. A trade costs exactly its optimum. Order generation and comparisons are extra work.

To force the factor for a given $r<h$, use one tile. On both tasks option zero has each entry $r$. Option one has $r$ marked entries equal to $h$, the rest one. Its total is higher, and missing even one mark leaves the paid sum below $hr$, since $(r-1)h+(h-r)<hr$. Option zero must be fully paid. Against deterministic readers put the single mark for $r=1$ last on each task in the order actually requested. Reply one on each preceding query to that option. Stopping earlier fails on a completion, and this transcript determines a fixed hard input. For randomized readers put $r$ marks uniformly and independently on the two tasks. Even adaptive queries leave the unseen marks uniform among the unrequested positions of that task. The expected price is therefore at least $h+r(h+1)/(r+1)$ per task, so some fixed array has at least this expected price. The case $r=h$ needs only the trivial factor one. These arguments include algorithms reading across tasks or tiles. At $h=4$, the deterministic and randomized factors are $8/5$ and $13/10$. For the sharp example at $r=1$ the losing side looks like three ones and a four.

## Costs on the fixed trained inputs

Retrospective study on the [archived cells](../calibration/clipping/) using only the /127 slices. The reader uses original block order. All these cells are positive. Each of the 540 exact knots agreed with the original second loss, first loss and mask, including the 214 tiles across all maps with opposed preferences. The lower bound uses a separate pass through **all** entries for hindsight. The online rule never receives those values.

| Maps | Minimum | Paid | Direct | Saved on maps | At minimum |
|---|---:|---:|---:|---:|---:|
| 14 development | 5,939 | 5,969 | 6,336 | 12 | 6 |
| 154 comparison | 65,196 | 65,586 | 69,696 | 138 | 55 |
| All 168 | 71,135 | 71,555 | 76,032 | 150 | 61 |

Assigning $512k$ scalar product terms per decoded rectangle gives 42,878,763,008 necessary in **these units**, 43,168,956,416 paid and 45,801,799,680 direct. The reader saved 5.75% of this decoded work and spent 0.68% above the minimum. All 17 maps requiring every cell saved none. Projection 000 used the minimum 214 of 224. Map 110 used twelve more than its minimum.

The rule still needs each reference rectangle once, since at least one weight option is complete per tile. With the reference charged as another dense product, the fractional term saving drops by a factor of $2/3$. Weight and activation preparation, scales, coding, verification, and irregular scheduling remain. The rule adds one comparison per step up to constants, two partial sums per task and a final test against the losing partials. Any refusal pays every missing cell. The frontier search in the replay checked 15,658 candidate extensions total, at most 1,204 per map. For $u$ trades a simple sorted merge can still take $O(g2^u)$ additions and $O(2^u)$ retained points. The checker uses sorting and carries a mask as well. Reading every loss to verify it separately defeats the saving. The retained witnesses and nonnegative partial comparisons verify optimality given exact paid replies. The full comparison is an additional research charge.

A direct solver can use the identical stopping rule. No wall-clock improvement, end-to-end advantage over that solver or lower bound on raw matrix computation follows. The service also gives up arbitrary-mask pricing.

## Replay

Run at the repository root with Python 3.11, assertions on. The small tests use all 256 binary arrays for two blocks, both completions of every candidate certificate until one succeeds, all 6,561 positive arrays with entries through three, and all four-block orders for the four worst-case constructions.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/cell-access
python3.11 -B "$d/fixed.py" | cmp - "$d/fixed.csv"
python3.11 -B "$d/test_fixed.py" | cmp - "$d/fixed.txt"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
