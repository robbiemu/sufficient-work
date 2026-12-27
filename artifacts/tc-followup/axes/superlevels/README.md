# The exact support price for two arbitrary reducing planes

Provisional result for [the weighted target](../../plans/weighted-planes.md). Independent review is pending. Both products may have arbitrary private widths. Common output rotations may use any ambient dimension. Write $e(M)=\sum_{jk}|M_{jk}|-\|M\|_*$, $\ell=\pi/4$, $f(x)=\cos x+\sin x-1$ on $[0,\ell]$ and $d=f(\ell)$. A fold is the minimum of an ordinary principal angle and its complement to $\pi/2$. Write $F(S,T)$ for the sum of $f$ on the folds, with unmatched dimensions contributing zero.

For any two matrices of ranks at most two in common output coordinates let $S_M(t)$ span the left singular vectors with singular values strictly above $t$. Then

$$
 e(M)+e(T)\ \ge\ \int_0^\infty F(S_M(t),S_T(t))\,dt. \tag{1}
$$

For two orthogonal reducing planes with positive scales $a_i,b_i$ and lines meeting at ordinary angles $\alpha_i$, only indices present on both sides contribute to the integrand. Thus (1) gives

$$
 e(M)+e(T)\ \ge\ \sum_{i=1}^2 \min(a_i,b_i)w_i,\qquad
 w_i=\cos\alpha_i+\sin\alpha_i-1.
$$

This allows either ordering on each side, unequal folds and complementary ordinary angles. The proof also allows each scale list to include its own scalar objective multiplier. Zero multipliers give the trivial bound.

## Proof of the integral

Set $D(S)=\sum_j\sqrt{(P_S)_{jj}}-\dim S$, with $P_S$ the orthogonal projector. Use the charge $C(S)=D(S)$ at rank two, zero at rank zero, and at rank one use

$$
 C(\mathbb R u)=f\big(\min(\ell,\arccos\|u\|_\infty)\big),\qquad \|u\|_2=1.
$$

The [single-matrix estimate (2)](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate), checked in the [alignment review](../../../tc-overnight/reviews/alignment/review.md#the-same-order-lower-bound), gives $e(M)\ge\int C(S_M(t))\,dt$. Indeed for singular values $A\ge B>0$ and leading direction $u$ its rescaled right side is $B D(\operatorname{im}M)+(A-B)C(\mathbb R u)$. For rank one use $\|u\|_1\ge1+C(\mathbb R u)$ by grouping the largest magnitude and the Euclidean length of the tail, or by $\|u\|_1\|u\|_\infty\ge1$ below the pivot threshold $1/\sqrt2$.

It remains to show $C(S)+C(T)\ge F(S,T)$. For any coordinate subspace $H$, $D(T)\ge F(H,T)$. Indeed split an orthonormal frame of $T$ into its rows in $H$ and its remaining rows. Each block's sum of row lengths dominates its nuclear norm. The two lists of singular values give the principal cosines and sines, with unit contributions for unmatched directions of $T$.

When $S$ is a line, its charge either reaches $d$ or pays $f(\delta)$ to move it to a coordinate line through angle $\delta<\ell$. For $T$ of rank two, the one fold changes by at most $\delta$. For two lines, the distances to their closest coordinate lines sum to at least their fold because the coordinate lines coincide or are perpendicular. The result follows from monotonicity and subadditivity of $f$ extended constantly beyond $\ell$.

Suppose both ranks are two, with folds $x\le y$. Order the tasks so $D(S)\le D(T)$. If $D(S)>F(S,T)/2$ the claim is strict. Otherwise

$$
 D(S)=f(\delta)\le [f(x)+f(y)]/2\le f(y).
$$

The [row lemma](../../reviews/principal-angles/row-geometry.md) gives a coordinate two-space $H$ at total ordinary angular distance at most $\delta$. By [angular transport](../../reviews/principal-angles/review.md#perturbing-and-folding-the-angles), after pairing before folding, the total positive shortening of the folds is at most $\delta$. Thus the folds at $H,T$ dominate a pair obtained by shortening $x,y$ by exactly $\delta$ in total. As $\delta\le y$, the smallest possible remaining sum of charges is

$$
 \begin{cases}
 f(x-\delta)+f(y)&0\le\delta\le x,\\
 f(x+y-\delta)&x\le\delta\le y.
 \end{cases} \tag{2}
$$

Indeed, at fixed sum concavity favors the most unequal pair. In the first case adding $f(\delta)$ pays for $f(x)$ in place of $f(x-\delta)$. In the second, $\delta$ and $x+y-\delta$ both lie in $[x,y]$ and sum to $x+y$, so their charges dominate $f(x)+f(y)$. Since $D(T)\ge F(H,T)$ this proves the claim and integration gives (1).

## Randomized frontier and deterministic contact

Use the [free-axis model and construction](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula). Each product has operator norm at most one. The common weight and private inputs round adjacently in range to ternary values, preserving scalar and product means. All assumptions hold conditionally on supplied modes. A common invertible inner change, common orthogonal left axes and private orthogonal right axes are free. Integer outputs give $E_t=D_t^{\rm loss}-N_t\ge e(T_t)$ above the separate floor $N_t=\|T_t\|_*-\|T_t\|_F^2$. Use unweighted scales below.

For a budget on $E_2$, start at $(E_2,E_1)=(0,\sum_i a_iw_i)$ and add the two vectors $(b_iw_i,-a_iw_i)$ in decreasing order of $a_i/b_i$. Join consecutive points by segments, then continue at zero. This is the exact conditionally randomized minimum for all feasible budgets. Every positive price $\lambda$ gives $E_1+\lambda E_2\ge\sum_i\min(a_i,\lambda b_i)w_i$ by (1) applied to $T_1,\lambda T_2$. The endpoints are attained by choosing which task aligns in each plane, using the shared partial-identity lift and separate private singular columns. Mixing neighbors takes one mode bit in addition to the $2k(m+n_1+n_2)$ scalar bits under the cited conventions.

**With two positive folds, deterministic contact on a positive-price supporting line requires a whole-plane allocation.** At equality the lowest interval of (1) has positive length and forces $D(S)+D(T)=F(S,T)$ for the full images. Strict concavity in (2) forces $\delta=0$ or $\delta=x$. The other possible endpoint $\delta=y$ requires $x=y$ by the ordering of the row costs.

* At zero, $S$ is coordinate because every projector diagonal is zero or one. Take this as task 1. Split the rows of task 2 along $S$. The two block nuclear norms, tested against the respective normalized projections of the paired left singular vectors and their private right vectors, sum to at least $\sum_i b_i(1+w_i)$ with prices absorbed. Indeed the projected vectors are orthogonal within each block. This already pays the full support bound, so equality requires the first task to pay zero excess and the second to pay $\sum_i b_i w_i$. This is a whole-plane point.
* At $\delta=x>0$, the row costs are $f(x),f(y)$. The move of $S$ to $H$ uses the entire angular allowance $x$, since any smaller shortening strictly increases the minimum in (2). The row lemma bounds the sum of the charges on the two angles of the move by $f(x)$. Strict subadditivity forces one angle zero. Equality in the strictly concave diagonal estimates of that lemma forces the single high deficit and single low mass each onto one row. At $x=\ell$ the tied case of that lemma gives the same conclusion. Thus $S$ consists of a coordinate and a line tilted on a separate pair of rows. Apply the same argument to $T$ with allowance $y$ using the second branch of (2), which is still strictly decreasing up to $y$. Each image has one tilt. The two tilted pairs must be disjoint, since a component of at most three coordinates can support only one positive fold. Each tilted pair must see one coordinate of the opposite image.

In the second case the disjoint tilted pairs give a principal basis, one direction per image per plane. The basis change from the original paired directions is the same orthogonal matrix $O$ on both sides after ordering and signing. Indeed the positive principal cosines identify the lines by the polar factor of projection between the images. Only equal ordinary angles may mix. For task 1 the Euclidean norm of the private coefficient vector on direction $j$ is $\sqrt{\sum_i O_{ij}^2 a_i^2}\ge\sum_i O_{ij}^2 a_i$. Its multiplier in the sum of output row lengths is $1+w_j$ if tilted, one otherwise. Apply the same estimate on task 2. Subtract the two nuclear norms. On every tilted direction the resulting weighted average of the charged scales is at least the corresponding average of $\min(a_i,b_i)$, so summing already gives the support price. Equality therefore forces both root-mean-square inequalities to be equalities on every direction. Each direction is a singular line and the whole-plane assignment uses the actual joint scales.

Consequently the deterministic infimum strictly exceeds the randomized value at interior decreasing budgets that are not supported whole-plane points. Otherwise compactness of the outer orthogonal groups gives limiting entrywise costs satisfying the same budget and support equality, hence just such a whole-plane point. The exact deterministic curve between contacts remains open here.

## Example and boundary

Take the two cosine-sine pairs $(21,20)/29,(4,3)/5$ with $a=(4/5,3/5)$ and $b=(3/5,1/2)$. A realization uses the identity shared weight and the two pairs of scaled singular lines in disjoint coordinate planes. In $(E_2,E_1)$ the polygon goes through $(0,414/725),(36/145,6/25),(13/29,0)$. At budget $18/145$, a fair mixture of the first two policies gives $294/725$, strictly below every deterministic policy.

The unmodified row integral $e(M)\ge\int D(S_M(t))\,dt$ fails. Start with
$$
 M_0=\begin{pmatrix}3/4&0\\7/16&3/4\end{pmatrix}
 =\frac15\begin{pmatrix}3&-4\\4&3\end{pmatrix}
 \operatorname{diag}(1,9/16)
 \frac15\begin{pmatrix}4&3\\-3&4\end{pmatrix}.
$$
Replace the first row by sixteen copies divided by four. This is an isometric embedding. The integrated row-length sum is $4(33/40)+73/80=337/80$, exceeding the entrywise norm $335/80$. The nuclear baseline cancels on both sides. To fit exactly twice the task rank, append one zero row and seven orthogonal columns of norm $1/1024$ on the repeated rows, each a normalized zero-sum Hadamard contrast on a block of four rows times that scale. This can only increase the integrated row lengths and adds $14/1024<2/80$ to the entrywise norm. The rank is now nine in eighteen dimensions. Any orthonormal frame of the orthogonal complement supplies the second directions of nine reducing planes. This obstructs a single-matrix proof with raw row charges. It leaves (1) at higher ranks open.

The [quadratic row estimate](quadratic.md) gives a different support test in all ranks. Can one charge higher-dimensional spectral subspaces while retaining the line truncation that makes (1) work?

## Reproduction

From the repository root run

~~~sh
set -o pipefail
python3.11 -B artifacts/tc-followup/axes/superlevels/check.py | diff -u artifacts/tc-followup/axes/superlevels/check.txt -
shasum -a 256 -c artifacts/tc-followup/axes/superlevels/inputs.sha256
(cd artifacts/tc-followup/axes/superlevels && shasum -a 256 -c SHA256SUMS)
~~~

The standard-library replay checks the rational examples and the two price calculations. The proofs above supply the general assertions. This is exploratory work toward the [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
