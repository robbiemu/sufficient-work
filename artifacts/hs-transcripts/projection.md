# Signing against errors shared across intervals of coordinates

A [factorization of the row differences](factorization.md#when-the-current-transcript-already-suffices) can certify a mask exists. Here is a version with **charged deterministic construction**. The algorithm keeps the signed sums along many given directions small throughout rounding. The main table may be visible only through a fast circuit. An unknown row can be far from every row in that circuit.

## Guarantee

Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement), including large registers. For $1\le m\le d$ take normalized bank vectors $u_i$ (or zero), and $\lambda=\sqrt{2\ln(4md)}$. Supply a raw square sign table $T$ by a [linear circuit](../kh-sprint-2026-12-19/h1/circuit.md) of size $S$. Also give $W\in\mathbb R^{d\times k}$, $k=\widetilde O(d)$, with Euclidean row norms at most one.

The data for $W$ have the following form. Arrange the $d$ physical coordinates and $k$ auxiliary coordinates in one known order. Allow unused positions anywhere in that order, for a supplied power-of-two length $D\ge d+k$ with $D=\widetilde O(d)$. For every split of a dyadic interval into its two children, the part of $W$ between physical positions on one side and auxiliary positions on the other is supplied as a product of two matrices of inner dimension at most $r=\mathrm{polylog}(2d)$. Supply both directions of the split. Every entry belongs to just one such rectangle. Storage and traversal take $O(Dr\log(2D))$. This includes disjoint groups with a few known patterns per group and the interval example below. It imposes no ordering or rank assumption on $T$.

Use
$$
 L=\lceil\ln(128mD)\rceil,\quad C=\lceil e^4\lambda\rceil,\quad
 \beta=1/(10^8 L C^2),\quad \alpha=\sqrt{2/\beta}.
$$

In $\widetilde O(S+md)$ work we can construct signs $s$ with
$$
 \max_{p,i}|T[p,:]^\top(u_i\odot s)|\le\lambda-1/(3\lambda),
 \qquad
 \|W^\top s\|_\infty\le 300\alpha L.                                    \tag{1}
$$
Rows in inner products are treated as column vectors. The statement holds for sufficiently large $d$. The second estimate is $O(\ln^2(2d))$ even for columns with large norm. The first retains a portion of the slack in the basic exponential argument.

For [the transcript objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) this gives a direct sufficient condition. For every possible row $a$ and input $i$, allow a different row $t$ of $T$ up to sign and any decomposition
$$
 u_i\odot(a-t)=W f+e,\qquad
          300\alpha L\|f\|_1+\|e\|_1\le 1/(3\lambda).                    \tag{2}
$$
Apply (1) and the triangle inequality. The procedure never needs the assignments, coefficients or errors. If the hypothesis follows from the promise and previous observations costing $P$, the total is $P+\widetilde O(S+md)$. It does not need a product on the supplied unknown matrix. Proving (2) or finding cheap data $T,W$ for a general transcript remains open. The conclusion controls a full set of compatible rows, even when the worst row depends on the mask.

## The projection used in one step

Take the [relative walk](converse.md#spending-the-products) for $T$ with our $L,C,\beta$. Write $x\in(-1,1)^d$ for its current point, $\delta_j=1-x_j^2$ and $\Delta=\operatorname{diag}(\delta)$. Also maintain $y\in\mathbb R^k$. Start both at zero. Set
$$
 A=\Delta W/\alpha,\quad
 M=\begin{pmatrix}I&-A\\-A^\top&-I\end{pmatrix},\qquad
 \Pi=M^{-1}+\operatorname{diag}(0,I_k).
$$

Permute to the supplied order and extend $M,\Pi$ by the identity on padding. By block inversion $\Pi$ on the original space equals
$$
 \begin{pmatrix}I\\-A^\top\end{pmatrix}(I+AA^\top)^{-1}
                \begin{pmatrix}I&-A\end{pmatrix}.
$$
It projects orthogonally off the columns of $(A;I)$. Every physical coordinate vector loses squared norm at most $1/\alpha^2=\beta/2$ because its inner product with $(Az,z)$ has magnitude at most $\|z\|/\alpha$.

For a label $(i,\sigma)$, $\sigma=\pm1$, and row $p$ use
$$
 b_{ij}=\tanh(\lambda u_{ij})1_{\{|\lambda u_{ij}|<2\}},\qquad
 c_j=\frac{\sigma T_{pj} b_{ij}\delta_j}{1+\sigma T_{pj}b_{ij} x_j}.
$$
The entries of $c/C$ are affine in $T_{pj}$ with coefficient envelope $|u_{ij}|$. In the second-moment construction of [the improved rounding proof](../h-geometry/rounding.md#directions-at-each-step) request the tests
$$
 \Pi(c/C,0),\qquad \Pi e_j,\qquad e_j\qquad(1\le j\le D) ,                \tag{3}
$$
padding by zeros as needed. Their norms are at most one. The last, unprojected, tests control the transform columns inside that algorithm. We give the implementation below. Use additive accuracy $\beta/4$ and call the resulting directions $w_l$, $1\le l\le g$ with $g=\mathrm{polylog}(2D)$.

Project the directions by $\Pi$ and call the physical and auxiliary parts $v_l,q_l$. Then, denoting uniform average by a bar,
$$
 \overline{(c^\top v_l)^2}\le\|c\|^2+\beta C^2,\qquad
 1-\beta\le\overline{v_{lj}^2}\le1+\beta,\qquad
 \overline{q_{lj}^2}\le1+\beta .
$$

The one-sided bound on $c$ is enough. Take $D_0=2C\sqrt g$, $h=(10^8 LC^2 D_0)^{-1}$ and $J=\lceil128L/h^2\rceil$ steps. For every $l$ and $\xi=\pm1$ propose
$$
 x'=x+\xi h\Delta v_l,\qquad y'=y+\xi h q_l .
$$
By orthogonality to $(A;I)$, $W^\top x+\alpha y=0$ holds **exactly** at every state.

## Ensuring both bounds

Use the same two terms as in the relative walk and add one more. At step $j$ the score is
$$
 \frac1{2md}\sum_{i,p,\sigma}\prod_a(1+\sigma T_{pa}b_{ia}x_a)
 +\frac{(1-h^2/8)^{-j}}{10d}\sum_a\sqrt{1-x_a^2}
 +\frac{(1+2h^2)^{-j}}{100D}\sum_{a=1}^k\cosh(y_a).
$$
The first two terms obey the same averaged multiplier bound $1+4\cdot10^{-8}h^2/L$ as [there](converse.md#spending-the-products), since only the displayed second moments and length enter. For the third, $|h q_{la}|<1$ by the coordinate upper bound. Averaging over the two step signs multiplies each cosh by $\cosh(hq_{la})\le1+h^2q_{la}^2$. After averaging over $l$ the rescaled term does not grow.

Pair the two row orientations as in the relative walk. Round each coefficient of the linear argument of cosh to denominator $\lceil10^7 Ld/h^2\rceil$ and use a [degree-one packed query](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes) on $T$ across the bank. All other factors and scores can be computed directly. Each proposed total has multiplicative error at most $\exp(h^2/(10^7L))$ in either direction.

Taking a minimum estimate keeps the score below $1.2$, since it starts below $1.12$ and the accumulated multiplier is at most $\exp(2.4\cdot10^{-7}Jh^2/L)$. Hence $\|y\|_\infty\le \ln(240D)+2Jh^2<270L$. Round $x$ to the nearest signs. The second term gives $\max_a\delta_a\le(12d)^2 e^{-32L}$, so each coordinate of $W^\top x$ changes by at most $d\max_a\delta_a$. This proves the second assertion in (1).

Each product in the first term grows by at most $\exp(C\sqrt d\max_a\delta_a)<1.01$ on rounding. Its final value is below $1.22\cdot 2md$. The [clipped exponential bound](converse.md#spending-the-products) gives the first assertion in (1) since $\ln(2/1.22)>1/3$.

## Charging the projected tests

An arbitrary fast matrix applied to the vectors of (3) could destroy the disjoint supports used for packed evaluation. The hypothesis on sibling blocks prevents this. We spell out the required matrix operations, all in the exact-real model.

**Tree calculations.** Represent a square matrix by its diagonal and factored off-diagonal blocks on every pair of siblings. Call the maximum inner dimension the rank bound. For polylogarithmic rank bounds the following operations all cost $\widetilde O(D)$.

1. Apply the matrix or its transpose to one vector. At each level apply the stored factors directly. The same calculation on any principal subtree costs its length times a polylogarithm.
2. Represent a sum of rank-$b$ updates, one supported inside each node, for $b=\mathrm{polylog}(2D)$. Restrict each update to all descendant sibling blocks and the diagonal. Each stored location gets contributions from at most $1+\log_2 D$ ancestors. Concatenate the factors, so the new rank bound is $O(b\log(2D))$.
3. Multiply two matrices given this way. On each node split into block diagonal restrictions $X_0,Y_0$ and off-diagonal parts $X_1,Y_1$. Recurse for $X_0Y_0$ and add $X_0Y_1+X_1(Y_0+Y_1)$ on this node. The two terms have low rank. Obtain their factors by step 1 on the columns of the left factor of $Y_1$ and the right factor of $X_1$, respectively, using the transpose in the second case. Step 2 now applies. We need only a constant number of matrix multiplications.
4. Obtain $\Pi$. Each principal restriction of $M$ is invertible by the same block formula, with the selected rows and columns of $A$ and identity padding. Recurse on the children to invert their block diagonal $M_0$. Each sibling block has rank at most $2r$ since both orientations of $W$ may contribute. The off-diagonal part includes this block and its transpose. Write it as $UV^\top$ with at most $4r$ columns in each factor and add
$$
 -M_0^{-1}U(I+V^\top M_0^{-1}U)^{-1} V^\top M_0^{-1}.
$$
This is the inverse update by direct multiplication. The [rank regression](projection_check.py) has $r=2$ and a rank-six update, so $2r$ for the entire update would be insufficient. A vector in the kernel of the small matrix would map under $M_0^{-1}U$ into the kernel of $M$, forcing the vector itself to be zero. Store each update once. To apply a child inverse, sum its leaf and node updates by levels. This costs the child length times a polylogarithm and avoids compounding the rank bound while recursing. Convert by step 2 once at the root. Add the auxiliary diagonal.

**One rotation proposal.** Use the rotation construction for the tests (3) with $L'=L^2$ and accuracy $\beta/4$. At a given stage the paired blocks are dyadic intervals in the supplied order. The exponent before multiplication by the current temperature is a difference of two energies for any test vector $z$, of the form $z^\top B z$. The matrix $B$ is block diagonal on these pairs. On each pair it is the difference of two Gram matrices, each formed by $g$ slot vectors supported on the pair. This holds through every rotation, before discarding either half.

Store these slot vectors as the ordinary compression routine does, with $O(gD)$ entries over a stage. The unprojected coordinate tests keep the norm of each transform column at most $\sqrt2$ by induction through the chosen compressions. Within-stage rotations preserve it even on a proposed step. In particular $\|B\|_{\rm op}\le2D$ also holds on a proposed step by the squared Frobenius norm of the slot matrix. Use steps 2 and 3 to form
$$
                                   E=\Pi B\Pi .
$$
Now all coordinate tests use only the diagonals of $B,E$. The other tests require $z^\top E z$ with **unprojected** $z=(c/C,0)$.

Use the diagonal of $E$ and twice the cross terms for the two children of each parent. To bound coefficient sizes, orthonormalize the left factors of each sibling block, skipping dependent columns. Reexpress the right factors by taking inner products with that orthonormal basis. The resulting entries have magnitude at most $1$ on the left and $2D$ on the right, since the latter are entries of the block multiplied on the left by a matrix with orthonormal rows. Exact comparisons and square roots suffice. This costs $\widetilde O(D)$ even if the original description was ill-conditioned. There is no bit-complexity conclusion.

At a fixed level and factor slot a cross term summed over the parents has the form
$$
                  \sum_{(I,J)} (l_I^\top z_I)(r_J^\top z_J).
$$
It is a quarter of the difference of the sums of squares of the sums and differences of the two forms. For each choice the linear forms have **disjoint supports**. Absorb the coefficients into the two input channels for the affine expression in $T_{pj}$, using just the physical positions. Drop empty parents. There are at most $d$ remaining and at most $d$ listed positions. One [power-sum call](../kh-sprint-2026-12-19/h1/powers.md#interface) per choice then suffices across all $m$ inputs, both orientations and every row of $T$. Treat the diagonal as a sum over singletons, for example by separating positive and negative coefficients and multiplying by square roots of their absolute values.

Round the two input arrays for each call on a common grid of mesh $D^{-40}$. The coefficients are $O(D)$ before rounding. Each linear form changes by at most $2D^{-39}$ and is originally $O(D^2)$. Summing the square errors over at most $D$ forms, polylogarithmically many levels and slots, and multiplying by the polylogarithmic temperature gives $O(D^{-36}\mathrm{polylog}(2D))$ exponent error. The numerators remain polynomial in $d$. As in [the rotation analysis](../h-geometry/rounding.md#directions-at-each-step), the exact mean of cosh for every proposal from a valid state is below two. The log of cosh is 1-Lipschitz. Thus these errors suffice for the inverse-polylogarithmic additive accuracy needed to choose each rotation and preserve the invariant. Only the estimates are rounded. The selected transforms, projected directions and state updates use exact reals.

This accounts for all projected tests in $\widetilde O(S+md)$ operations per proposal, including assembly. The direction construction and outer walk use only polylogarithmically many proposals, so the same bound holds in total. This gives (1).

## What a hierarchy can cover

Let $d$ be a power of two. For every dyadic interval $I$ use a column $w_I$ equal to a chosen pattern of magnitudes at most one there, zero elsewhere, divided by $\sqrt{1+\log_2 d}$. Each position lies in just one such interval per scale, so row norms are at most one. Take the physical indices as leaves in order and assign each auxiliary index to the leftmost leaf of its interval. Give each leaf a consecutive bundle of positions, padding all bundles to a common power of two of size $O(\log(2d))$. A sibling split of bundles separates only columns for intervals containing the split, at most $1+\log_2 d$ of them. Inside one bundle the rank is bounded by the bundle size. These rank factors and all nonzero entries cost $\widetilde O(d)$ to write.

For one arbitrary unit input take pattern $u/\|u\|_\infty$ on each interval before the division above. If a possible row differs **additively** from a representative by a piecewise constant sequence of total variation $V$, including the absolute initial value, write the sequence as a sum of suffix indicators weighted by its increments. Each suffix is a union of at most $1+\log_2 d$ dyadic intervals. Thus (2) holds with $e=0$ as soon as
$$
 900\lambda\alpha L(1+\log_2 d)^{3/2}\,\|u\|_\infty V\le1.
$$
For a flat input this allows variation of order $\sqrt d/\ln^4(2d)$, regardless of the number of individual changed cells. A multiplicative flip on a long interval of an alternating template row can have large additive variation. The distinction is essential.

In [the unrestricted tensor transcript](factorization.md#an-unrestricted-transcript-separating-the-two-hypotheses), use one auxiliary column per block $b$, namely $W_t[a_b,:]$ supported there. With the known Walsh center this is the disjoint group case, and the coefficient sum is at most $2b_*/\sqrt d=2d^{-1/14}$. Thus (2) holds eventually even though the mean peak of fair signs diverges polynomially. This gives a charged way to finish after the observations. To see the mechanism on one block of size two, if its pattern is $(1,-1)$, a mask with both signs equal annihilates every multiple of that pattern. Opposite signs give a response of magnitude twice the coefficient.

The tensor transcript itself costs nearly a full scan. With the corresponding group promise supplied at the start the construction needs no matrix probes. With neither a promise nor useful observations there can be independent arbitrary signs on every coordinate of one possible row, which rules out common flat signing. The missing step is to **obtain** a useful factorization cheaply or bound the cost of resolving the residual part that it misses.
