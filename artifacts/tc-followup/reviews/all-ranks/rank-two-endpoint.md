# An exact second-floor solver when the first product has rank two

**Proposed result awaiting independent review.** In the [shared ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model), fix $D_2=N_2$. Allow arbitrary rank and spectrum for $C_2$, arbitrary private widths, and arbitrary common ambient dimension. If $C_1$ has rank two, the following finite list gives the exact minimum of $D_1$, including when the [spectral-block nuclear bound](spectral-endpoint.md) is strict.

Take a matrix $Z$ whose two orthonormal columns span the row space of $C_1$ and write $K=C_1 Z$. For each distinct eigenvalue of $H_2=C_2C_2^\top$, including zero if present, let $E_s$ be its spectral projector. Form the $2\times2$ positive semidefinite matrices

$$
M_s=K^\top E_sK .
$$

For a candidate orthonormal basis $r,t$ of $\mathbb R^2$ put

$$
x_s=\sqrt{\max(r^\top M_s r,t^\top M_s t)},\qquad
T_s(r,t)=x_s+\frac{|r^\top M_st|+\sqrt{\det M_s}}{x_s},
$$

with $T_s=0$ for a zero block. For every $M_s$ that is not a scalar multiple of $I$, include one of its eigenbases as a candidate. If all blocks are scalar, use any single basis. Then

$$
\boxed{\min_{D_2=N_2} D_1=\min_{(r,t)\ \rm candidate}\sum_s T_s(r,t)-\|C_1\|_F^2.}
$$

The first private plane has at most one candidate per anisotropic spectral block, independent of its multiplicity. After the spectral projectors and their $2\times2$ Grams are available, at most quadratically many constant-size block evaluations suffice. This count excludes the ambient eigendecomposition and construction of the transforms. For $\operatorname{rank} C_1\le1$ the spectral-block nuclear bound itself is attained because all its private Grams have a common one-dimensional support.

## Proof

At the second floor the common axes must diagonalize $H_2$ and may be chosen freely inside its eigenspaces. In any first private orientation, the active two-dimensional first row space embeds isometrically into the full private coordinate space. The existing [plane compression lemma](../../../tc-overnight/shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm) supplies a single 2D rotation weakly decreasing the 1-norm of every row. It works across every spectral block at once for the proposed output axes. Conversely any orthonormal basis of the active private plane extends to a full private transformation. Thus it suffices to minimize entrywise costs at a common $r,t$ with the remaining first private columns zero. [Independent plane-compression review](../../../tc-overnight/reviews/axes/review.md)

At fixed $r,t$ the two columns in block $s$ are $u=E_sKr$, $v=E_sKt$. Their longer norm is $x_s$, their absolute inner product is $|r^\top M_st|$, and their parallelogram area is $\sqrt{\det M_s}$. Across arbitrary output axes inside this block, the exact minimum of the entrywise sum is $T_s(r,t)$. The transposed two-vector calculation attains this value by putting the longer vector on one coordinate and resolving the shorter into its parallel and perpendicular components. [Two-vector calculation](../../../tc-overnight/shared/theory/nuclear-axes.md#private-right-rotations-and-the-common-axis-tradeoff) One recovers the same expression when the shorter vector vanishes or both vectors are collinear. The minimizing block axes can be chosen independently. Active directions lie in $\operatorname{im}A$ since each $E_s$ preserves that space. Complete the axes there first, then outside. The [shared lift](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) attains the exact entrywise costs for both products.

It remains to minimize the sum over a single angular variable. Regard private bases modulo signs and interchange, so their orientation $\psi$ is a circle of circumference $\pi/2$. For each anisotropic block let $\psi_s$ be its eigenaxis basis and $z_s$ the shortest distance to $\psi_s$ on this circle. The eigenvalues of $M_s$ are $a_s^2>b_s^2\ge0$. The expression $T_s(r,t)$ is exactly the function

$$
c_s(z)+\frac{a_s b_s+(a_s^2-b_s^2)\sin z\cos z}{c_s(z)},
\qquad c_s(z)=\sqrt{a_s^2\cos^2z+b_s^2\sin^2z},
$$

at $z=z_s\in[0,\pi/4]$. It is increasing and concave by the derivative calculation in the linked two-vector proof. A scalar block contributes a constant. Cut the circle at each distinct eigenaxis candidate. On any gap and for each fixed $s$, the distance $z_s(\psi)$ is the minimum of the distances along the two arcs to successive lifts of $\psi_s$. These are affine on the gap, as no lift lies in its interior. Thus the distance is concave there, including at a possible maximum $\pi/4$. Composing with the increasing concave block cost yields a concave function on every closed gap. The sum attains a minimum at an endpoint of some gap. A single candidate gives a gap whose two endpoints represent the same basis. All isotropic blocks give a constant. These observations prove the formula.

## A strict-gap example with unequal nonzero angles

Take $A=I_6$, $C_2=\operatorname{diag}(1,1,1/2,1/2,0,0)$, and

$$
C_1=\frac18\begin{pmatrix}
4&0\\0&1\\9/5&12/5\\-8/5&6/5\\1&0\\0&1
\end{pmatrix}.
$$

The joint image is six-dimensional, and $N_2=1/2$. The first product has squared Frobenius norm $1/2$, hence meets the norm bound. Work temporarily before its factor $1/8$. The three block Grams are

$$
M_A=\operatorname{diag}(16,1),\qquad
M_B=\tfrac15\begin{pmatrix}29&12\\12&36\end{pmatrix},\qquad
M_C=I_2 .
$$

The projected first columns in the last block span its two dimensions. The squared sines of the two principal angles to $\operatorname{im}C_2$ are the eigenvalues of $(M_A+M_B+I)^{-1}$, namely $1/(16\pm2\sqrt{13})$. Both angles are strictly interior, distinct, and below $\pi/4$.

There are two candidate orientations. At the coordinate basis the three costs are $5,13\sqrt5/5,2$. At the eigenbasis of $M_B$, with axes $(3,4)/5$ and $(-4,3)/5$, they are $109/\sqrt{265},5,2$. Since $169\cdot53<109^2$, the coordinate basis wins. Restoring the scale and subtracting the squared norm gives

$$
\min_{D_2=1/2}D_1=\frac{15+13\sqrt5}{40}>1 .
$$

Minimizing each block in its own private basis would give exactly $1$. The noncommutation of $M_A,M_B$ prevents that separate choice. Widening the first input by isometrically embedding its two active private directions preserves the value. This example has no assumption that both left Grams reduce the canonical principal planes. It addresses the endpoint for arbitrary input spectra. [Exact checks](check_new.py) · [Expected output](check_new.txt)

The prior [joint-rank-three solver](../../axes/rank-three.md) covers full budgets with a different dimension bound. The [flat allocation theorem](../../../tc-overnight/shared/theory/deterministic-planes.md), [nonflat lower bound](../../../tc-overnight/shared/theory/nonflat-spectra.md), [oppositely ordered weighted cases](../../../tc-overnight/shared/theory/weighted-planes.md), and [same-order two-plane theorem](../../../tc-overnight/shared/theory/same-middle.md) address principal-plane allocation over ranges of budgets. Here $C_2$ can have unbounded rank and eigenspace multiplicities. Positive second excess permits output axes outside its spectral blocks and requires a different argument.
