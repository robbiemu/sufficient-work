# A counterexample to a universal minimum

**It rules out a guarantee for a class of solutions.** At fixed positive rates, choosing the best possible encoders and the best possible real product books need not give a least error on the first product at a feasible budget for the second. This refutes any universal assertion of attainment under the contract below. It leaves room for sharp lower bounds, algorithms approaching those bounds and exact solvers on other contracts. [Sao et al., §10, Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) asks a question. No theorem of that paper is contradicted.

## Contract and a four-draw test

One observation consists of three scalars $(X,Y_1,Y_2)$. Each of the three fields transmits one bit. Before observing the sample, choose three fixed public pairs of finite real numbers. Their precision and magnitude are free. The receiver multiplies its decoded $X$ value into each private value. Both outputs must use that **same** decoded weight. No clipping, per-draw transform, extra decoder randomness or subsequent remapping is available. Each error $D_i$ is the mean squared deviation from $XY_i$.

| Equally likely input | Required products |
|---|---|
| $(0,2,0)$ | $(0,0)$ |
| $(1,4,0)$ | $(4,0)$ |
| $(4,2,1)$ | $(8,4)$ |
| $(4,2,2)$ | $(8,8)$ |

For $D_2\le B$, negative budgets are infeasible. Every nonnegative budget is feasible. The [two exact-face calculations](../shared/theory/exact-faces.md) give the whole answer.

| Access at the encoders | Minimum $D_1$ at $B=0$ | Infimum $D_1$ for every $B>0$ | Positive budgets where a minimum exists |
|---|---:|---:|---|
| Each sender sees only its input, even with shared coins | $4$ | $0$ | $B\ge2$ |
| One sender sees all inputs, even with randomization | $10/3$ | $0$ | $B\ge4/3$ |

For example at $B=1/8$ use a local code. Decode weights $0,1$ to the same small positive $t$ and $4$ to $4$. Decode first inputs $2,4$ to $2,4/t$ and second inputs $0,1,2$ to $1,1,2$. The losses are $(t^2,t^2/2)$. Start at $t=1/2$. Halving $t$ quarters both errors, but the first input word $4/t$ has no finite limit.

A reason no other local code can do perfectly on the first task here is that the repeated input 2 must decode nonzero on the high states. Hence the zero state needs a zero weight. The positive first targets then use the only remaining weight. The second task has to fit $0,4,8$ using two levels, costing at least $8/4=2$ even with the best pair of levels. With joint access the sender can instead use a zero first private word for the zero state. Optimizing that option lowers the cutoff to $4/3$, still above this budget. See [the independent table calculation](../reviews/word/review.md) and the [Lean challenge, solution and fixtures](../shared/word/README.md). The strict-improvement theorem guarantees a smaller **first** error within the same budget. It need not improve both coordinates of an arbitrary feasible code.

## Earlier result and what the argument adds

With fixed assignments the used products are entries of a partial rank-one matrix, with private indices for the two tasks in different columns. Nonclosure for partial rank-one completion is known. [Hadwin, Harrison and Ward, Proceedings of the AMS 134 (2006), Example 7 and Theorems 5 and 8](https://www.researchgate.net/publication/261932522_Rank-One_Completions_of_Partial_Matrices_and_Completely_Rank-Nonincreasing_Linear_Functionals) distinguish exact completion from approximation. Their three-entry example has a diverging missing entry. Their cycle and zero conditions and component rescaling already explain the qualitative fixed-pattern obstruction. The [scale graph](../shared/theory/scale-graph.md) is a directed implementation of that distinction. It checks agreement on multiply observed entries first.

The sprint also has to rule out **changing the pattern** by choosing better encoders. The distinct second outputs and first-to-second ratios in the [all-alphabet construction](../shared/theory/attainment.md) force the alphabet to stay occupied. For each choice of positive bit counts there is a bounded finite law with the failure, even with joint stochastic encoding. This is a different law for each rate, with no assertion that ordinary training matrices are likely to exhibit it. [The exact budget theorem](../shared/theory/exact-faces.md) gives the full threshold for every member with local encoders. The small-budget obstruction survives any encoder class between the local deterministic and joint stochastic extremes. These statements make no priority claim.

## How a cap changes the answer

For finite sources and compact encoder choices, imposing $|u|,|v|,|w|\le A$ restores existence at every feasible budget. The [scale graph proof and independent replay](../reviews/scale-graph/review.md) quantify the cost.

* With fixed assignments admitting arbitrarily good but imperfect fits, let $L$ count the arrows on a longest chain of necessary scale separations. The minimum sum of squared losses is of order $A^{-4/L}$.
* With unrestricted local or joint maps, if errors can vanish in the limit then two scales suffice. Either finite books achieve zero, or the sum is of order $A^{-4}$. Arbitrary prescribed assignments need not have that exponent.
* In this four-state case, $A\ge4$ permits $(256,128)/A^4$ simultaneously. For $D_2\le b/A^4$ the optimal $A^4D_1$ tends to 256 for $b\ge128$ and to infinity for $0\le b<128$. An infinite **scaled** limit alone does not mean infeasibility. At $A=16$ the displayed construction gives $(1/256,1/512)$.
* For each fixed $0<B\le 1/32$ in this example, the best first error is of order $A^{-4}$ as $A$ grows. A cap on magnitude still charges no precision. A representable finite grid can have a larger error.

For a prescribed kernel the graph calculation is linear in listed task events and vertices with direct indexing or expected constant-time dictionaries, counting arithmetic operations. Searching freely over encoders can require many tables. The one-bit audit enumerates 256 separate and 4,096 joint assignments. There is no inference-speed claim.

## Boundaries that matter

* A third second-input word suffices to send all products exactly in the example. With local access, extra first-input words alone cannot repair the exact-product obstruction at small budgets.
* A receiver allowed arbitrary postprocessing can identify the four states with three bits. Matrix or vector decoders and charged transforms need their own analyses.
* Bounded **input** amplitude alone offers no protection. All three source coordinates can be rescaled into the unit interval. Strictly positive target products on every atom of a finite scalar law do restore existence under the compact, book-independent encoder hypothesis in [the positivity proof](../shared/theory/attainment.md#a-boundary-at-strict-positivity).
* A prescribed finite menu, including the [measured W4A8 policy](shared.md), does attain its minimum at feasible budgets. [Many measured optima](midpoint.md) evade any single weighted price. That is another failure mode. The finite menu has a minimizer, whereas the designed real books here can have only an infimum.

The obstruction addresses a quantifier that matters whenever a sharp converse is paired with an attaining construction. It leaves the [broader finite-rate criterion](../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open.
