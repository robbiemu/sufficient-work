# Can one product serve both tasks?

27 December 2026. Exploratory refinement after the completed small-model comparisons, before any trained measurement of [fused.cpp](fused.cpp). The [original comparison](plan.md), including the 7B extension, keeps its own decision rule. In particular, a later method cannot retroactively win that comparison.

## Motivation and controlled test

At the first ceiling on the 154 refreshed Qwen2.5-0.5B comparison maps, the exact-first, bounded-second method took 4.62–4.65 s including reads, close to the direct reader's 4.58–4.60 s. Its two product calls prepared the same weight twice, once as integer digits for the price and once as binary64 for the constraint. That extra scan is avoidable.

Retain the exact control's integer digit grid and both exact code products. Compare the following two new uses of this same work with **all eight** existing exact priced methods.

* **Fused bound** uses the first 32 columns for exact prices. Use the leading digits alone for all second-loss centers and enclose the missing terms. Invoke the [existing optimistic solver](decisions.py). When needed, finish both exact second alternatives from the cached grid.
* **Fused endpoint** also forms exact prices first. Compute the second loss only for the unconstrained winner. Use the complementary recipes on the first tighter request that needs them. Both reductions use the same cached grid. This is a stronger all-exact control for evaluating whether intervals helped.

Give both methods the same digit selection, compact or sparse rule, word checks, width splits, physical products and memory cap as [direct](products.md). Both may need arbitrary-width arithmetic. In that case compute both tasks exactly and retain the results. Charge every copy, scan, solve, refusal and fallback before release. Cache state after release and charged recovery are separate from the small transmitted answers. A new comparison process reopens the original authenticated inputs. Old coefficients or frontiers never initialize these methods.

Use all previously declared **development** maps on the refresh. Four rotations of the ten methods use cyclic starts determined by map position and the reverse orders, with disjoint caches. Use the [same 64 ceilings and tie rule](plan.md#requests-reuse-and-boundary-cases), issued in order, then probe every current knot and its two neighbors. Check every cell, decision and delivered price against the same references. Any terminal cap or disagreement precludes success. Report ordinary use and boundary probes separately. The candidate is the fused bound. No tuning by map or selection among winners.

First test Qwen2.5-0.5B and Pythia-160M. Continue to a larger validation only if the fused bound beats the fastest exact priced alternative in at least three of four rotations **on each model**, at both the first and the 64th prefix. Credit competitors their polling and serialization costs. Apply that gate also to the 7B development maps before considering a separate comparison. Otherwise stop at development. Development is exploratory, whatever the outcome. Run inside the same elapsed-time ceilings, guard and private worker, with priority given to completing the original study.

## Arithmetic

Use the [existing digit split](products.md#exact-original-and-loss) for a row $w_i$ and an activation column $x_j$. Write
$w_i=2^{e_i}(2^{h_i}H_i+L_i)$ and $w_i^*=2^{e_i+h_i}H_i$, and likewise for $x_j$. Define

$$
M_i=\|w_i\|_\infty,\qquad R_i=\operatorname{nnz}(L_i)(2^{h_i}-1)2^{e_i}.
$$

Write $N_j,S_j$ for the analogous activation quantities. The truncation is toward zero. Thus $\|w_i^*\|_\infty\le M_i$ and $\|w_i-w_i^*\|_1\le R_i$. Expand the difference as $(w_i-w_i^*)x_j+w_i^*(x_j-x_j^*)$. Its magnitude is at most $R_i N_j+M_i S_j$. On a $64\times32$ cell this bounds the squared Frobenius norm of the change in the original product by

$$
Q_0=\Big(\sum_i R_i^2\Big)\Big(\sum_j N_j^2\Big)
+2\Big(\sum_i R_iM_i\Big)\Big(\sum_j S_jN_j\Big)
+\Big(\sum_i M_i^2\Big)\Big(\sum_j S_j^2\Big).
$$

Only three sums per side are needed. The binary64 leading grid is an exact integer product. Scaling by powers of two is exact here. Even the smallest nonzero component is on the $2^{-133}$ lattice. The largest tail mass is below $2^{144}$ since the scale of a dropped digit group is at most the row peak when the tail is nonempty, and each row has fewer than $2^{15}$ entries. All nonzero terms and sums above are normal in binary64, with at least $2^{-532}$ spacing and magnitude below $2^{570}$. Each mass uses a product of integers of at most 15 and 24 bits followed by an exact binary scale. The remaining operations are nonnegative products and sums. At most 128 rounding factors affect each contribution including both sides, the product of sums and their final sum. With $u=2^{-53}$, $\gamma_{128}/(1-\gamma_{128}) < 2^{-40}$ where $\gamma_d=du/(1-du)$. The rounded sum in ticks $q$ is on the loss lattice and $Q=q+\lceil q/2^{40}\rceil$ bounds the product perturbation in the same squared units.

For each recipe, let $T$ be the lifted rounded sum of squares for the leading product minus the exact decoded product. As in the [ordinary-product bound](products.md#ordinary-product-and-enclosure), $a=\lceil T/2^{39}\rceil$ bounds its reduction error. If $U$ is the exact loss for the leading product, then $U\le T+a$. Expanding the squared norm and applying Cauchy–Schwarz gives

$$
|D_2-T|\le a+2\left\lceil\sqrt{Q(T+a)}\right\rceil+Q.
$$

All outward rounding after the two binary64 sums uses Python integers. The result starts with valid first prices and second intervals, precisely the input required by the priced gate. No probabilistic assumption on the discarded digits enters this bound. It can be loose enough to trigger fallback.

The portable [adversarial check](test_fused.py) compares both logical halves of a joint construction and the exact refinements to integer dot products, including a second-half lift failure, arbitrary-width paths and width 18,944. It also exhausts the masks of small examples at, below and above costs, in both request orders. Testing and the [decision proof](lean/README.md) have different scope. Lean does not verify the compiled arithmetic or timings.
