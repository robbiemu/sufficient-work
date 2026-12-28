# The dyadic objection affects the cosine interpretation

**Verdict.** The proposed negative determinant is correct. All four reports retain their registered decisions for the saved numbers. Limit the claim of exactness to ranking, sign and membership comparisons on the frozen numerical keys. Some saved dot products and norms cannot all be exact inner products of real vectors. Keeping the selected IDs, candidate gradients and centering pool fixed suffices to transfer the measured directions.

This independent check uses base `40977a9` and the 73 files in [inputs.sha256](inputs.sha256). It uses the original [plans](../../plans/training.md), [four-query control](../../plans/reuse.md), [paths](../../plans/query-paths.md), [cutoffs](../../plans/cut-order.md), [radius](../../plans/optional-radius.md) and [selection cells](../../plans/selection-cell.md). All IDs are zero based.

## A failure inside the allowed domain

For [four-14](../../t/four/four-14.json) and [final-14](../../t/panels/final-14.json), take full candidate 2 of `moral_scenarios`. Let $V$ be its squared norm, $d$ its four dot products after skipping the singleton control, and $Q$ the four-query matrix. Convert binary64 entries exactly to dyadics **before** taking $G=(Q+Q^T)/2$. The principal matrix in order candidate 2, query 2, query 0, multiplied by $2^{40}$, is

$$
\begin{pmatrix}A&A&B\\A&A&B-1\\B&B-1&C\end{pmatrix},
\quad
A=86627275867621312,\quad B=-9638592384160028,\quad C=71300137124362376.
$$

Its determinant is $-A$. The first two vectors would have squared distance zero, yet their products with the third differ. Even on the registered ray from uniform weights to query 2 at $t=1-2^{-55}$, $(d^Tw)^2/(V w^TGw)-1$ is positive, about $1.91\times10^{-34}$.

The [exact replay](check.py) checks every symmetric block by integer elimination. A positive pivot permits a Schur complement. A zero diagonal requires a zero row. Of 3,328 candidate blocks with diagonal $V$, cross terms $d$ and query block $G$, 35 fail. All 35 are full rows on panel 14. The path keys $k$ use a binary64 square root of $V$ and a binary64 division of each $d_j$ by that result before exact comparisons. With unit candidate diagonal and cross terms $k$, 34 head and 34 full blocks fail, all on panel 14, all already violating a two-coordinate Cauchy inequality. For candidate 2 the endpoint excess $k_2^2/G_{22}-1$ is about $5.30\times10^{-17}$ head and $2.30\times10^{-16}$ full. [Replay output](check.txt) lists the IDs.

## Decision checks

All 52 query matrices are positive semidefinite after exact symmetrization. Each reported simplex minimum $a$ has a feasible witness $x$ with $x^TGx=a>0$ and $Gx\ge a\mathbf 1$. Expansion about $x$ gives $w^TGw\ge a$ over the entire simplex. All candidate norms are positive. The augmented defects therefore leave every required norm test satisfied.

* [Four](../../reports/four.json) uses the recorded numerical cosine computation at the center. The singleton and four-query orders agree with direct recomputation on every panel. All 26 separate aggregate update matrices are positive semidefinite after symmetrization. The measured raw and centered directions and their threshold comparisons reproduce for the head and label controls. Panel 14 gives 16 shared IDs and centered cosine 1 for the four-query head control.
* [Paths](../../reports/paths.json) and [radius](../../reports/radius.json) use the keys $k$ and omit the common positive query norm. Direct sorting at every ranking tie and between successive ties on panel 14 gives pilot maxima 0, 70, 70 and full maxima 0, 304, 304 for center, moderate and unrestricted. All eight pilot prefixes agree with the saved intervals. The best endpoint is $695326834988617/6981734308077041$ inclusive. Full validation reaches 1 inclusive. Across all panels, strict-cutoff trit counts, switch counts and boundary counts reproduce.
* [Cells](../../reports/cells.json) gives the same center memberships, exact capacities, endpoint ownership and direction and recall transfers as the independent check. At the open common endpoint $8169673187599172/52518149453952149$ on panel 14, ID 2 ties ID 4 on ray 2 and enters by priority. As a sensitivity example, decreasing coordinate 2 by one adjacent binary64 step for each of the 19 identical copies of that key keeps the original full set at all four vertices there. Changing the keys can change exact boundary decisions.

## A perturbation that preserves every decision

Two diagnostics change only the query matrices in memory. Adding $2^{-40}\operatorname{diag}(G)$ suffices for positive semidefiniteness of every raw and normalized block. Center orders still agree when the new mean squared norm is rounded once to binary64.

A sharper check takes $s=(1,1,-1,-1)^T$ and $\delta=2\,\mathrm{ulp}(\max_j Q_{jj})$ and adds $\delta ss^T$ to each original query matrix before symmetrization. All modified entries remain exactly representable in binary64. All blocks in both checks pass. The center sum is unchanged exactly and in the actual binary64 summation. For any simplex weight the squared norm increases by $\delta(s^Tw)^2\le\delta$. On panel 14 the increments are bounded by $2^{-36}$ head and $2^{-35}$ full, each below $3\times10^{-15}$ relative to its simplex minimum. Across all 52 matrices the relative bound is below $9\times10^{-13}$.

These retrospective sensitivity checks keep $d,V,k$ and the measured update matrices fixed. Thus **every** path comparison and cutoff is identical, even at isolated ties. The sign of each norm test, the center choices and the transfer decisions stay fixed. Numerical minima can change. Each family of repaired candidate blocks separately permits a Euclidean completion with unconstrained candidate cross terms, by taking projections onto the shared query span and adding independent orthogonal residuals. Joint consistency with the measured updates and the error relative to unobserved exact gradients remain unverified. No original input or selection rule was changed.

## Reproduction

Run from the project root with the bundle at its intended location.

```sh
review=artifacts/tc-overnight/reviews/dyadic-object
(cd "$review" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

The Python standard library check verifies all input digests before computation. A successful replay has no diff. This review covers the numerical objection. It did not reacquire model outputs, repeat timing, or rederive the risk bounds. The independent direct sweep of every ranking interval is confined to panel 14. The invariance argument applies to all 26 panels.
