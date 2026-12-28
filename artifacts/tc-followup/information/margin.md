# How far from 0.8 can all 1,953 bits stay?

The [three-query construction](three-queries.md) can encode every answer string on 63 distinct updates even if all the off-diagonal cosines stay at least $1/320$ from $4/5$. There is a sharp limit to this robustness. A balanced split of the updates determines it. This result concerns **binary messages** and how many sign patterns arbitrary encoders have to support. The larger lower bound on adaptive linear measurements in the main theorem has its own, potentially much smaller, margin.

Fix $r\ge3$ nonzero vectors and $0<\rho<1$. Label each unordered pair high or low. Require cosine at least $\rho+\delta$ on high edges and at most $\rho-\delta$ on low edges. Allow arbitrary ambient dimension. Every pattern occurs if and only if $0\le\delta\le\delta_*$, for nonnegative margins, where $\delta_*$ is the positive root of
$$
 (1-\rho+\delta)(1+(r-1)(\rho-\delta))
        -4\rho\delta\lfloor r^2/4\rfloor=0.                         \tag{2}
$$
For $r=63,\rho=4/5$, $0.003226629203<\delta_*<0.003226629204$.

## A matching obstruction and construction

For a split of sizes $p,q>0$ put $a=1-\rho+\delta$ and $d=\rho-\delta$. Label pairs within each part low and crossing pairs high. For unit vectors, each of the two group means has squared norm at most $d+a/p$ or $d+a/q$, while their dot is at least $\rho+\delta$. Cauchy–Schwarz requires
$$
 (d+a/p)(d+a/q)-(\rho+\delta)^2
 = \frac{(1-\rho+\delta)(1+(r-1)(\rho-\delta))-4\rho\delta pq}{pq}
 \ge0.
$$
Take $pq=\lfloor r^2/4\rfloor$. The numerator is a downward quadratic, positive at zero and negative at $1-\rho$, giving the necessity. For the latter sign, both factors on the left product are at most one there, and at least one is strictly smaller, with both strictly greater than $-1$.

Conversely take the matrix $U$ with diagonal one and each off-diagonal exactly $\rho+\delta$ or $\rho-\delta$ as labeled. For any test vector split the entries by sign, assigning zeros arbitrarily. The smallest quadratic form over all labels uses the split above. With total positive and absolute negative masses $s,t$, the value is bounded below by
$$
 (d+a/p)s^2+(d+a/q)t^2-2(\rho+\delta)st .
$$
Indeed the sum of squares in each group is at least its squared mass divided by its size. Both diagonal coefficients are positive since (2) on its nonnegative side implies $1+(r-1)d>0$. The determinant test holds because $pq\le\lfloor r^2/4\rfloor$. For just one nonempty group the same argument gives $(d+a/r)s^2>0$ for nonzero mass. Thus every such $U$ is a correlation matrix, positive definite below the endpoint. Factoring it realizes the labels.

There are finitely many patterns. For each $\delta<\delta_*$ the construction of Section 3 in the main theorem therefore admits **one common choice** of small scales for all $T=\gamma U$ and an open neighborhood of $\gamma R$. The scores and all paid entries stay fixed. Thus $\delta_*$ is also a supremum over such instances. We do not need endpoint attainment with the additional fixed gradient observations.

## Explicit constants for the gradient example

[The exact check](three_check.py) constructs the 64 candidates at $k=16$ for Section 2 of the main theorem. Use inactive line $-1024$, $L=260,C=4096$, $\gamma=2^{-50}$ and $\epsilon=2^{-54}$. These are existence scales in real arithmetic. They create very small centered updates and are unsuitable for a binary64 test of a cancellation-prone Gram.

Here is the verification of the whole cube $|U_{ij}-R_{ij}|\le1/320$ including diagonal variation. Put $c=\mathbf1/64$ and $A=(V^+)^\top$. By the tree differences one recovers the centered candidates from the selected sums. Specifically, subtract the central candidate, express each displacement by summing signed differences along the tree, use the first selected sum to recover the center, and set the last row by zero total. The checker verifies $V^\top A=I$ and $\mathbf1^\top A=0$. Its maximum absolute row sum is $b=1923/16$.

Use $T=\gamma U$ in (3) of the main theorem. Each $Y_{ii}$ is between zero and $y=\gamma(1+1/320)b^2$. In coordinates $[c,V]$, the mean entry is $1-\operatorname{tr}(Y)/64$ and the off-block is $-\operatorname{diag}(Y)^\top V/2$. The bottom block $T$ has smallest eigenvalue at least $\gamma(1-\rho-63/320)=\gamma/320$ by the entry error bound. The prescribed visible rows have squared norms at most $p=2\epsilon^2$ and the contrast columns have absolute sum $l=24$. Subtracting their Gram leaves a mean entry at least $1-y-p$, off-block entries at most $l(y/2+p)$ in magnitude and bottom eigenvalue at least $\gamma/320-63pl^2$. The mean lower bound is positive and
$$
 (1-y-p)(\gamma/320-63pl^2)>63l^2(y/2+p)^2.
$$
The Schur complement is positive. Thus every perturbation in this cube gives an actual residual Gram, including the independent high and low choices at margin $1/320$. For example, changing just the comparison between the first two winner sets flips one of 1,953 answers with no change to a candidate score.

Run `python3.11 -B artifacts/tc-followup/information/three_check.py` from the repository root and compare with the [transcript](three_check.txt). The checker includes every affine intersection, all open intervals, the strict grid samples, the basis identity, the uniform Schur bound and the signs of (2) at the two stated rational endpoints.
