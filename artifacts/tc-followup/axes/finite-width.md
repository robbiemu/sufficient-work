# A rank bound for the entire conditional error curve

Consider the [in-range ternary model](../../tc-overnight/shared/theory/nuclear-axes.md#model). Both products have operator norm at most one. A single invertible inner transform, a single orthogonal output transform and individual orthogonal input transforms are fixed before rounding. Every coefficient uses adjacent unbiased rounding and both products must have the correct mean in these axes. Correlation is allowed. The same weight is used twice. The sender knows the pair of private inputs. Every scalar field costs two bits even when it is constant. Real transforms are free side information.

The [simplex example](simplex-price.md) shows why counting just the nonzero singular directions in the optimization can give the wrong price. The following bound permits extra directions while removing dependence on large ambient shapes from the rotation search. There is also a lift for **two rank-deficient factors**. It needs enough inner coordinates, though no lower bound on positive singular values.

## Data and precheck

Write $A$ for the $m\times k$ shared matrix, $B=[B_1\ B_2]$ with $n=n_1+n_2$ columns, $C_i=AB_i$, $C=[C_1\ C_2]$ and
$$
 a=\operatorname{rank}A,\quad b=\operatorname{rank}B,\quad
 r=\operatorname{rank}C,\quad q_i=\operatorname{rank}C_i .
$$
In a common orthonormal basis of $\operatorname{im} C$, take any thin $r\times q_i$ factors $Z_i$ of the two output Grams, $Z_i Z_i^\top=C_i C_i^\top$ in these coordinates. Define
$$
 p=\begin{cases}r&r\le3,\\
 \min(m,r(r+1)/2+1)&r>3,\end{cases}
 \qquad
 w_i=\begin{cases}q_i&q_i\le3,\\
 \min(n_i,q_i(q_i+1)/2)&q_i>3.\end{cases}
$$

One of the following three tests suffices.

1. $a\ge p$. In particular a weight of full row rank passes.
2. Let $E_i$ consist of the $i$th block vectors whose extension by zero on the other block belongs to $\operatorname{row}B$. For each $i$ require $\operatorname{row} C_i\subseteq E_i$ and $\dim E_i\ge w_i$. In particular full column rank of the concatenated inputs passes.
3. $k\ge a+b+2r+4\min(p,w_1+w_2)$. This allows both earlier tests to fail. It suits representations padded with unused inner channels.

Given these data, take a common frame $U\in\mathbb R^{p\times r}$ and private frames $V_i\in\mathbb R^{w_i\times q_i}$, all with orthonormal columns. Use empty frames at rank zero. Write
$$
 F_i=\|U Z_i V_i^\top\|_{1,e}-\|C_i\|_F^2,\qquad N_i=\|C_i\|_*-\|C_i\|_F^2 .
$$
Here $\|\cdot\|_{1,e}$ sums the magnitudes of the entries. Below $N_2$ the second budget is impossible. Otherwise the least first distortion at second budget $s$ is exactly
$$
                     \min_{U,V_1,V_2}\{ F_1:F_2\le s\}.             \tag{W1}
$$
The same program is a lower bound without a successful test. The formula prices **every** budget, with a construction for each. It need not use the same transforms at different budgets. The continuous compact search can be solved exactly for algebraic data by real quantifier elimination on the frame constraints and signed absolute values, requiring feasibility and no cheaper feasible point. The number of variables in the reduced problem is bounded in terms of $r$ alone. There is no claim that this solve is fast. Computing the two products, testing subspaces, finding the bases and lifting the solution are additional work.

## Why these widths suffice for the converse

The integer decoded products and correct product means give the entrywise lower bound in any axes. Every oriented pair has the frame representation before truncation at widths $m,n_i$, by extending isometries on its joint image and separate row spaces. The converse needs to preserve only the two **total** costs. First shorten each private frame. Write its nonzero rows as $\sqrt{x_j}v_j^\top$ for unit $v_j$ and $x_j>0$. The frame identity is $\sum_j x_j v_jv_j^\top=I$. For fixed other frames the affected entrywise cost is a sum of nonnegative multiples of $\sqrt{x_j}$. Beyond $q_i(q_i+1)/2$ rows a nonzero dependence among the outer products gives a direction along which the identity stays fixed. The direction has both signs by the trace. Choose the sign with nonpositive cost derivative and go to the first zero weight. Concavity guarantees no increase. This is the [private-width argument](../reviews/rank-endpoint/transport.md) with the derivative made explicit.

Apply the same argument to the common frame, with **one additional homogeneous equation** forcing the directional derivative of the second cost to vanish. There is a direction when the count exceeds $r(r+1)/2+1$. Choose its sign using the first cost. Both concave sums remain below their tangents all the way to the first zero. Repeat and pad with zeros. At ranks at most three the [reflection argument](compression.md#eliminate-one-coordinate-by-a-reflection) directly gives the stronger indicated bounds. This proves (W1) as a converse simultaneously at all budgets. The $+1$ is sufficient, with no assertion of necessity. For a single fixed nonnegative weighted sum one may drop the extra equation.

## Realizing the answer

Extend a minimizing choice of frames to actual orthogonal changes $L,R_i$. Put $A'=LA$, $B'=B\,\operatorname{diag}(R_1^\top,R_2^\top)$, $T=A'B'$. It has the two displayed frame products on the active coordinates. We use the [rectangular orbit lemma](../../../drafts/gauge-floors.tex). Centers $X,Y$ have the form $A'G,G^{-1}B'$ exactly when
$$
          XY=T,\qquad \operatorname{im}X=\operatorname{im}A',
           \qquad \operatorname{row}Y=\operatorname{row}B'.          \tag{W2}
$$
Indeed $Yv\mapsto B'v$ is an isomorphism because the kernels agree. Its restriction identifies the intersections with $\ker X,\ker A'$ by the common product. Extend to an isomorphism of the two kernels and use corresponding lifts of a basis of a complement of $\operatorname{im}T$ in $\operatorname{im}A'$ to complete the map. This gives $G$.

For test 1 extend the common axes to put the image of $A'$ on the first $a$ coordinates, containing all $p$ output axes. The [partial identity](../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) attains the entrywise bounds. For test 2 extend the private maps so that the first $w_i$ axes of each block lie in the rotated $E_i$. For $Y$ use all these coordinate rows, then an orthonormal completion in $\operatorname{row} B'$ to $b$ rows. For the corresponding columns of $X$ use just the respective columns of $T$, then zeros for the completion. In $a-r$ unused slots take zero input and an orthonormal complement of $\operatorname{im}T$ in $\operatorname{im}A'$ for the weight. Pad with zeros. There is room since $a+b-r\le k$. This meets (W2). Every active input row is deterministic and adjacent rounding of the active weight columns attains both bounds. The completions multiply exact zeros.

### A correlated lift for test 3

It suffices to give centers satisfying (W2) and producing a ternary output in each entry with the sign of that entry of $T$ or zero, and mean $T$. This attains the lower bound coordinate by coordinate. No independent-input assumption is needed.

**Transmit the real center with zero realized product.** Take an orthonormal basis $f_1,\ldots,f_r$ of $\operatorname{im}T$. For each $f$ use four inner slots, each with centers $f/2$ and $f^\top T/2$. The sum of their real products over all $f$ is $T$. Both vectors before division by two have entries in $[-1,1]$ by the two operator norm bounds. In each slot flip a fair bit. On one side round $f$ adjacently and use zero input, and on the other side use zero weight and round $f^\top T$ adjacently. Each individual scalar then has the required adjacent law at its center. The realized product is always zero.

**Transmit the desired random row with zero real product.** For any nonzero row $t=T_{i,:}$ let $h=\max_j|t_j|$ and take a signed column $x$ of $T$ with $x_i=h$. Use four slots, in two ordered pairs. Every weight center is $x/2$. Input centers are $t/2$ twice and $-t/2$ twice. Their real products cancel.

* Draw $Z$ uniform in $[0,1]$ and an independent fair position $J\in\{1,2\}$. In row $i$ of the weights, each pair is one-hot at $J$ if $Z<h$ and all zero otherwise. In every other row $d$ use the **same** adjacent draw with mean $x_d/2$ across all four slots.
* In input column $j$ use all zeros unless $Z<|t_j|$. If active, put $\operatorname{sign}(t_j)$ at position $J$ in the first pair and $-\operatorname{sign}(t_j)$ at the other position in the second pair. All other entries are zero.

The random position gives every scalar its required mean and adjacent support. The output in row $i$, column $j$ equals $\operatorname{sign}(t_j)\mathbf1_{\{Z<|t_j|\}}$ since activation implies $Z<h$. All other rows cancel identically. Each center column is in $\operatorname{im} T$, each input row in $\operatorname{row}T$. Repeat on at most $p$ rows. Alternatively transpose this **second step** and interchange the rounded factors to use at most $w_1+w_2$ column groups. Transposing is legitimate because this step needs only the entry bound and produces a single pair of matrices, split into private column blocks after transposing back.

The real center block spans the two required product spaces. Add $a-r$ slots with zero input and $b-r$ with zero weight to complete the respective spaces in (W2), using orthonormal complement vectors. With padding this costs $4r+4\min(p,w_1+w_2)+a+b-2r$ slots. This proves test 3. The construction permits correlations even between the weight and the private inputs. It does not implement streaming in which the shared weight must be sent before either input is known.

## Example and boundary

Take the [two-product obstruction](two-product-obstruction.md#one-budget-and-two-products) with its original products of combined rank 14 in 15 output dimensions. Replace the identity weight by an orthonormal basis of the joint image padded with zero columns. Use the basis coordinates of the two products as inputs padded with zero rows. Now $a=b=r=14$, $p=15$, $q_i=w_i=10$. The first two tests fail, the latter because 20 independent coordinate rows cannot be contained in a 14-space. At width $116$ the third passes. The exact price $10875/4096$ at $s=N_2$ from [the simplex calculation](simplex-price.md) is unchanged. At width 115 this test is silent.

The scalar payload is $2k(m+n)$ bits, including all padding. Initial factorization, gauge changes, dependent draws, dense decoding and any setup of instance-specific axes must be budgeted separately. The criterion reduces **optimization dimension**, without implying a reduction in multiplication time. The main remaining gap here is which thinner factorizations also attain the entrywise program when both available spaces are too small. Clipping, priced axes and [bias within modes](averaged.md) have different converse problems.
