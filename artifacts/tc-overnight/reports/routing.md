# When can independently optimal blocks share their private words?

**Practical question.** Two products use one stored weight word. Each routed input supplies its own private word. If different weight banks reuse some of those private messages, can we optimize each bank separately at a common price and still realize all the predictions? The following tests need the routing and frequencies before solving for the reconstruction words. They can differ even on two banks. They concern real-valued words and **fixed** assignment rules. For free assignment see [the matrix threshold](matrix.md) and [prescribed missing minima](../shared/theory/forced-budgets.md).

## What to count

A shared message selects an $m\times k$ matrix $U_i$. Task $t$ selects a $k\times n_t$ private matrix. A slot means one column of a private matrix, including its task and label. Collect the slots used with positive probability by each shared message. The message sees all columns of each such word. Group identical sets of more than $k$ slots into a single large class $S_i$. Keep the smaller rows separately, including size $k$. Within a large class require the positive pair frequencies to factor into a row weight times a slot weight. For single-row classes this is automatic.

This structure arises when several serving banks have a common reference and private requests. Charge the three separately rounded field lengths. With $p$ shared and $q_t$ private words the books occupy $pmk+k(q_1n_1+q_2n_2)$ real entries. The model permits unrestricted real reconstruction entries, identity transforms, no clipping and no nearest rule. Assume finite target second moments. Losses are expected squared Frobenius errors. A budget limits the second expectation.

## Choose a test before fitting

| Routing and data | Conclusion |
|---|---|
| Large-class to slot graph is a forest. Each small row meets each component at most once. All large-class conditional means are strictly positive entrywise. | [Positive theorem](../shared/theory/forest.md) gives feasibility, a sharp value and attaining words at every feasible budget. For $m\ge k\ge2$ the graph tests are also necessary for the guarantee uniformly over these positive sources. |
| Same forest and small rows, arbitrary signs and zeros | [Signed theorem](../shared/theory/signed-forest.md) computes the infimum, distinguishes feasibility and attainment at every budget, and constructs optimal words or feasible approximations. |
| Cycles allowed, all large stacks have height at least $k$ | [Slot-count theorem](../shared/theory/routing-count.md) below is sharp for the universal infimum above the second floor. [Assembly](../shared/theory/routing-assembly.md) checks actual full-rank local solutions. |
| Large stacks have height at least $k$ and their classes share exactly the same $k$ slots, with pairwise disjoint extra sets | [Tight support theorem](../shared/theory/tight-routing.md) gives the exact condition for generic attainment **simultaneously** at all budgets. |

The last two results use full-dimensional rectangular mean tables for their generic statements. A set of measure zero in that space can contain every target of a structured workload. None of these structural counts estimates deployment prevalence. The [measured projection census](shared.md) tests the finite-grid policy on its own registered population.

## One price and the caveat at equality

On each observed pair, remove the variance about its conditional mean. Stack the means in each large class with the square roots of their pair masses. Let $H_{it}$ be the resulting output Gram for task $t$ in class $i$, $k_i$ the lesser of $k$ and the stack height, and $K_j$ the sum of the largest $j$ eigenvalues. Let $C_t$ be the total conditional variance plus the sum of the large-class traces. The independent floor is $b_t=C_t-\sum_i K_{k_i}(H_{it})$. Small rows contribute no excess in this relaxation.

At price $\lambda$ the best rank-limited projections capture the top eigenspaces of $H_{i1}+\lambda H_{i2}$. For allowance $B\ge b_2$ the relaxed first loss is
$$
 L(B)=C_1-\inf_{\lambda\ge0}
 \left\{\sum_i K_{k_i}(H_{i1}+\lambda H_{i2})-\lambda(C_2-B)\right\}.
$$
Below $b_2$ no code exists. Overlapping slots must use the **same vector**. On a forest with nonzero private vectors, an invertible basis change at each new class makes its one previously fixed vector agree. The positivity assumption guarantees nonzero projections. With signed means a zero on one side and a mandatory nonzero on the other can prevent equality. The signed proof tracks the zero requirements on the tree, treating the exact floor separately, reversing the tasks on the flat tail and testing the maximizing subspaces at positive price. At the floor there can even be an upward jump or infeasibility. A lower bound on an open interval cannot decide that endpoint.

[Forest review](../reviews/forest/review.md) · [Signed floor review](../reviews/signed-floor/review.md) · [Tied price review](../reviews/signed-face/review.md) · [Prescribed missing optima with fixed routing](../shared/theory/missing-budgets.md) · [Entry-cap audit](../reviews/missing/review.md)

## The count that survives cycles

Write $d_i=|S_i|-k$. With large stacks of height at least $k$, require for every nonempty group $J$ of distinct large classes
$$
                 \left|\bigcup_{i\in J} S_i\right|\ge k+\sum_{i\in J}d_i.
$$
**Exactly when this count holds**, the independent expression is guaranteed to be the true infimum for every $B>b_2$, uniformly over compatible source laws with the stated frequencies. Failure gives a source with a strict gap even in the limit. The converse keeps the index law and allows a compatible encoder. It does not hold an externally imposed nearest encoding partition fixed.

One reason is that a rank-$k$ dictionary on a union of $u$ slots has at most $k(u-k)$ free row-space coordinates. Independent full-rank restrictions may demand $k\sum d_i$. In the other direction, the count controls failures of independence among the extended local kernels. Perturbing a solution for a slightly smaller budget then gives feasible approximations on the required side. Check the inequalities by minimum cuts with one designated class forced into the set. A second forced class checks for one spare slot whenever $|J|\ge2$.

Under the basic count, for generic mean tables the exact floor and all except finitely many budgets above it attain the independent value. A spare slot for every nonsingleton group and intersections of size less than $k$ between each large and small row suffice to remove **all** exceptional budgets generically. When every pair of large classes shares exactly a common $k$-set and nothing else, the stronger count fails. There is still a sharp test. Each class taller than $k$ must have all common slots in one task, all extras in the other, and either $k=1$ or just one extra. No small row of size $k$ contained in the large union may include such a tall class's extra. Here the conclusion is for generic large data and **all** small targets. On a failed test, open sets of both success and failure exist. The troublesome budget can depend on the data.

For example at $k=2$ the two taller classes $(a,b\mid u)$ and $(a,b\mid v)$ pass. Adding a column to the first, giving $(a,b\mid u,w)$, loses the generic simultaneous guarantee. A simpler **value** failure has $(a,b,c\mid u)$ and $(a,b,c\mid v)$. Five slots cannot meet the required six. The [isometry example](../shared/theory/routing-count.md#losing-one-slot) forces first loss one although both local optima are zero. The [three-class example](../reviews/slot-count/review.md#a-separate-three-class-obstruction) forces $D_1+D_2\ge2/75$ even though each pair of classes can be fitted.

## Work and verification

Charge incidence extraction, probability checks, conditional statistics, and any products needed to form them. For stack heights $r_i$, dense Gram construction costs $O(\sum r_i^2|S_i|)$, and each dense price evaluation $O(\sum r_i^3)$ arithmetic. The number of prices, exact endpoint tests and tie calculations matter. On actual projected coordinates, intersect the constraints requiring dictionary rows to annihilate each extended local kernel and check dimensions on each restriction. Once the test passes, for $n$ slots and $M$ restrictions the [deterministic construction](../shared/theory/routing-assembly.md) tries at most $k(1+M\max(0,n-1))$ candidate rows, each with up to $M$ rank checks. Add coordinate changes, solves and product verification. There is no uniform numerical condition or wall-time guarantee.

[Independent count review](../reviews/slot-count/review.md) checked 10,700 six-slot supports, 2,331 additional small-row cases and 1,296 assembly instances. [Tight-case review](../reviews/tight/review.md) checks the sharp boundary. For a different question, whether **all** prediction tables form a closed set, see [partial supports](../shared/theory/partial/closedness.md), [square outputs](../shared/theory/partial/block.md), [seven-draw width changes](../shared/theory/partial/widths.md) and the [partial](../reviews/partial/review.md) and [block](../reviews/blocks/review.md) reviews. The fixed-assignment [rank test](../shared/theory/source-rank.md) remains a fallback outside these easy classes. Locating actual exceptional budgets efficiently on general tight supports remains open.
