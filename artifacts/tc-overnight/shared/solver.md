# One stored projection for two populations

**Decision before calibration.** Count contiguous 64-output groups. With at most 16 groups, try the exact tiled solver if the weight scale recipe can be selected by group, both activation rules are fixed in advance and the metric is the sum of squared entry errors in each of two products. These conditions can be read from the dimensions, quantizer and objective. They imply the complete deterministic frontier fits the [registered state limits](../plans/shared.md), including a separate exhaustive control. They do not bound the time spent reading and calibrating the matrices. The theorem also applies beyond 16 groups, where the amount of search depends on the tradeoffs.

A use case is a single copy of a dense projection shared by technical and humanities requests. The weight codes and scales must be identical on the two traffic classes. Fixed activation preprocessing lets each request proceed without needing a second copy of the weights. A row scale is ordinary decoder metadata. Restricting the *choice of clipping recipe* to a group is an offline calibration constraint one can impose without a new inference kernel. It is a substantive restriction on the optimum. The [census](../reports/shared.md) reports both the group and the row versions. This is a finite-rate case of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). A free inner basis and coupled stochastic rounding require [other arguments](theory/gauge-frontier.md).

## Contract

Write $W\in\mathbb R^{m\times d}$, $X_j\in\mathbb R^{d\times n_j}$ for the finite BF16 inputs. Neither population can see a population-specific weight correction. With identity transformations the two losses are
$$
 D_j=\|W X_j-\widehat W\widehat X_j\|_F^2,\qquad j=1,2.
$$
Both products here use the exact represented values. This treats a projection in isolation, sharing no states between the two products except the weight encoding. An identical bias added to both the reference and the approximation cancels.

* For a nonzero row of $W$, take its maximum absolute value divided by 7 (recipe 0) or 8 (recipe 1). Each recipe has its own per-row scale. For each column of $X_j$, use the column maximum divided by 127 regardless of the weight recipe.
* Use scale 1 for a zero vector. Saturate to $[2^{-24},65504]$, round to nearest binary16 with ties to even, then divide each entry by that stored scale, round to nearest even integer and saturate to $[-7,7]$ or $[-127,127]$. Multiply by the scale to decode.
* With one most negative word reserved, the weight costs $m(4d+16)$ bits **once**. The two inputs cost $(n_1+n_2)(8d+16)$ bits in total. These are fixed logical lengths without packing overhead. There is no floating correction, second copy, transform index or hidden decoder input. Since the stored scale already specifies decoding, the recipe mask is an offline witness. An optimizer producing the mask still has to encode or retrieve the selected rows. The supplied masks reconstruct using the source weights and quantizer. They are not the weights.
* A separate expected-loss contract can select **one** complete encoding at random before use. Both products see that same draw. The offline instructions can hold up to two masks of $g$ bits each for $g$ groups and a probability. For a rational budget, a reduced numerator and denominator suffice. For instance, two self-delimiting binary integers recording their values plus one cost $2\lfloor\log_2(p+1)\rfloor+2\lfloor\log_2(q+1)\rfloor+2$ bits for $p/q$. An exact fair-bit draw can reject integers $\ge q$ from $\lceil\log_2 q\rceil$ bits. It uses fewer than two trials on average. Keeping both decoded options live or transmitting a choice later would change the accounting. There is no finite-description claim for an arbitrary real probability.

## Exact all-budget statement

Partition the output rows into nonoverlapping groups. For each group list any finite menu of allowed row encodings, shared across both tasks. The choices for different groups must form a Cartesian product. With fixed activations let $(a_{ih},b_{ih})$ be the two losses on the output rows of group $i$ under option $h$. For **every** budget $B$, the least first loss with second loss at most $B$ is the following staircase, including its left endpoints.

1. Start with the witnessed pair $(0,0)$ and an empty choice list. At the next group add each of its options componentwise to each retained pair, appending the corresponding witness. Keep one witness per equal pair. Drop every pair weakly worse in both coordinates and strictly worse in at least one.
2. Sort the final pairs by increasing second loss. Read the last pair whose second coordinate is at most $B$. If there is none the problem is infeasible. In particular, for nonempty menus the feasibility threshold is $\sum_i\min_h b_{ih}$. The final pair applies to every higher budget.
3. Apply the selected recipe to each group and use the same assembled matrix on both populations. Re-evaluate the sums to check a proposed witness. To check optimality, reconstruct the staircase or verify the coverage invariant below. Checking just the witness establishes an upper bound.

**Why this is sharp.** The squared norm sums over disjoint output entries. Replacing a recipe in one group has no effect on the other summands. At every step all retained pairs are attainable, and every attainable pair on the processed groups has a retained pair no worse in either coordinate. The empty prefix establishes both claims. Extending a covering pair by the very same next option preserves both inequalities. Pruning maintains coverage by transitivity. Strict increase of the retained second coordinates forces strict decrease of first coordinates, since otherwise one point would have been dropped. Thus every feasible competing assignment is covered by a passing point, whose first loss is at least that of the reported point. This proves the matching lower bound even for unsupported points, ties and zero losses. An empty menu yields no assignment. With zero groups the unique cost pair is zero.

The [Lean statement](lean/SharedPareto/Challenge.lean) and [proof](lean/SharedPareto/Proof.lean) cover **arbitrary finite nonnegative integer tables**, every decidable downward-closed test and rational budgets, with a valid index per input group. The proof builds from suffixes. It includes completeness of the entire Pareto set and recovery at each breakpoint. Positive common units turn the measured dyadic inputs into just such tables. This checks the discrete theorem. The translation from matrices, optimized Python implementation, timings and randomization have separate [arithmetic](../reviews/quant/review.md), [frontier](../reviews/pareto/review.md) and [census](../reviews/census/README.md) evidence.

## Two options and expected errors

Start at the second-loss minimum, breaking ties toward smaller first loss. A group with no first-loss improvement from switching can be fixed. Each remaining switch spends $c_i>0$ of second loss and saves $v_i>0$ of first loss. Call such a group crossed. If the start is $(a_0,b_0)$ and $s=B-b_0\ge0$, deterministic improvement is the largest $\sum_i v_i z_i$ with $\sum_i c_i z_i\le s$ and $z_i\in\{0,1\}$. With expected budgets the same expression holds with $0\le z_i\le1$. Necessity follows by taking the marginal switch probabilities. Sufficiency follows by sampling switches with those marginals, then using one complete draw for both products.

Sort by decreasing $v_i/c_i$ using exact rational comparisons. Switch in that order until the next switch would exceed the budget, then take just the fraction that fits. If all fit, take them all. For any $\lambda\ge0$ the improvement is at most
$$
 \lambda s + \sum_i \max(0,v_i-\lambda c_i).
$$
The rate of the fractional switch, a separating rate at a breakpoint, or zero after the last switch gives equality. Thus adjacent **whole masks** suffice. Equal-rate switches can be taken together and their two endpoints mixed. The deterministic guarantee obtained by rounding a single fractional switch down loses at most that switch's gain relative to this lower bound on loss. With ties one must first split the equal-rate group into individual switches for this last bound. A mean-feasible mixture need not meet the budget on each draw.

## Small exact conflict

Use $W=((8,1),(16,4))$ written as two rows and input columns $(127,0)^\top,(0,127)^\top$. Select per row. In units $127^2/512^2$, recipe pairs $(D_1,D_2)$ are

| Row | Divisor 7 | Divisor 8 |
|---|---:|---:|
| 0 | $(1,5329)$ | $(262144,0)$ |
| 1 | $(4,85264)$ | $(1048576,0)$ |

For example, $8/7$ rounds to $585/512$, so seven codes reconstruct $4095/512$ and one code reconstructs $585/512$. The two residual magnitudes are $1/512$ and $73/512$. Recipe 1 instead uses scale one and clips the eight to seven. The [independent check](../reviews/quant/check.py) gives the four breakpoints below. Bit zero selects clipping on row zero.

| Allowed second loss from | Minimum first loss | Mask |
|---:|---:|---:|
| 0 | 1310720 | 3 |
| 5329 | 1048577 | 2 |
| 85264 | 262148 | 1 |
| 90593 | 5 | 0 |

At budget 85264 the unique answer is mask 1. Mixing mask 2 with probability $1/16$ and mask 0 otherwise gives mean first loss $262163/4$ and mean second loss 85264. The second draw exceeds the budget. This strict gap also proves that no nonnegative weighted sum of losses with positive first coefficient can expose mask 1. Requiring both rows to use one recipe leaves only masks 0 and 3, so the deterministic answer at the same budget rises to 1310720. Padding the rows into different 64-row groups with zeros embeds the four-breakpoint case in the tiled class.

**Just outside the theorem.** If a downstream operation sums two output rows before measuring squared error, the loss on residuals $x,y$ is $(x+y)^2$. Its values at $(0,0),(1,0),(0,1),(1,1)$ are $0,1,1,4$. Every additive decomposition would require $0+4=1+1$. Opposite residuals can even cancel. A downstream metric, shared clipping cap or freely recalibrated activation can couple groups. Treating such a choice as fixed without optimizing it separately can give a false lower bound.

## Cost of getting and checking a curve

[Exact table construction](dyadic.py) reads the matrices, quantizes both choices and the activations, and computes a common reference and two decoded products. The dense arithmetic is proportional to $md(n_1+n_2)$ per product before exact-integer overhead. BF16 inputs lift to integer rows times powers of two. For $d<2^{30}$, split into signed base-$2^w$ digits with $w=\lfloor(53-\lceil\log_2 d\rceil)/2\rfloor$. Each exact binary64 digit dot has sum of absolute products at most $d(2^w-1)^2<2^{53}$. Products of codes satisfy the same precision bound. Integer shifts, scale units of $2^{-24}$, squaring, summation and a common divisor give the recorded tick size. Neighbor-midpoint comparisons in the original units check scale proposals and integer rounding including saturation. This argument assumes ordinary binary64 products and sums without reduced-precision substitution. A general exact reference may need multiple digit products. Calibration, encoding and verification remain real costs even if every choice is dominated.

[The binary solver](frontier.py) merges each staircase with a shifted copy, taking the smaller first loss at a common second loss and scanning for strict improvements. This implements the two coverage steps. For $r$ crossed groups and $s_i$ surviving states after $i$ switches, deterministic merge work is $2\sum_{i<r}s_i$ candidate visits after grouping and sorting. A transition needs at most $3s_i$ state slots across the two lists. Each record holds two integer costs and a $g$-bit witness. Sorting takes $O(r\log(r+1))$ comparisons and suffices for the mean curve. A resident sorted curve takes logarithmic lookup plus linear-in-groups witness checking. Loading saved tables, hashing and reconstructing curves are extra. Bit length, Python object overhead and raw tables are additional to the slot count.

The [measurement wrapper](measurement.py) charges both policies and the exhaustive control to **one** allowance per projection. For $g\le16$, even with $s_i=2^i$, there are at most $2^{17}-2$ merge visits and $2^{17}-1$ charged control nodes. The control retains at most $3\cdot2^{16}$ frontier entries plus the small auxiliary reservation. The emitted curves also fit. This is well within 50 million visits and one million resident points. The row relaxation can still stop on the residual allowance. More generally the bound with $r$ in place of $g$ applies to merges, so counting crossed groups after calibration can rescue a large projection. In an arbitrary binary table with $v_i=c_i=2^i$, all $2^r$ sums are Pareto. A cap refusal can coexist with feasibility. The mean lower bound and any passing integral witness then bracket the deterministic value. [Query the receipts](budget.py) to distinguish these cases.
