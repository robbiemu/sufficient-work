# When a shared nearest word is accessible on rectangular factors

For independent input columns, a small projected difference span lets one solve the **joint** nearest-factor problem by testing the weight book alone. On the boundary there are two additional ways it can fail. Both reduce to a condition on the span of the private preimages. A three-word example shows why merely checking the weight cell at the boundary is insufficient even with two independent products.

Use the [finite nearest-vector model](private-words.md) with arbitrary $A\in\mathbb R^{m\times k}$ and $B=[B_1\ B_2]$ of **full column rank** $r\le k$. No outer rotations, arbitrary shared $G\in GL(k)$, with one weight and two private words. Words in a book are distinct. Ties favor an earlier word in a fixed order. Weight choices can specify the two private books. Rates, losses and accounting are as in that note. Use
$$
 I=\operatorname{im} A,\quad D=AB,\quad J=\operatorname{im} D,\quad
 W= I\cap J^\perp,\quad a=\dim I,\quad c=\dim W,\quad l=k-r .
$$
In particular $c\le l$ by restricting $A$ first to the columns of $B$ then to a complement.

For a candidate weight $U$, test the nearest cell **inside** $I^k$, the space of matrices with columns in $I$. Denote it by $\mathcal C$. A competitor $U'$ gives
$$
 \langle X,H\rangle_F\le(\|U'\|_F^2-\|U\|_F^2)/2,\qquad
 H=P_I(U'-U).
$$
Use $<$ for higher-priority competitors. Keep the original norms in the constant. Put $\mathcal S=\operatorname{span}\{H\}$ and $p=\dim\mathcal S$. For a nonempty cell let $\mathcal F$ be the space of normals to its affine hull **within** $I^k$, of dimension $f$. Thus $\mathcal F\subseteq\mathcal S$. These tests are linear programs and linear algebra. Check feasibility with one common strict slack in $[0,1]$ maximized and required positive. On the feasible cell find which constraints are tight everywhere, by testing each one for strict feasibility as well. Averaging witnesses gives a point slack on all remaining comparisons, so the everywhere-tight normals span $\mathcal F$.

## Threshold

**Theorem.** Suppose $p\le l$. An empty $\mathcal C$ excludes $U$. For a nonempty $\mathcal C$ every pair of private words works with $U$ if $p<l$, if $f<l$, or if $c=0$. In particular a full-dimensional cell in $I^k$ works even at $p=l$. When $l=0$, $p=0$ implies all weight comparisons are constant and $c=0$.

The only remaining possible obstructions have
$$
 f=p=l\ge1,\quad c>0,\quad 0\in\operatorname{aff}\mathcal C,\quad
 \operatorname{im} H\subseteq W\quad(H\in\mathcal F).
 \tag{1}
$$
If any condition fails all pairs work. Even in (1) all pairs work outside the following types. In each listed type the test below is necessary and sufficient. Let $Y=[Y_1\ Y_2]$ have $r$ independent columns, with each block in the specified private nearest cell, including its tie predicates.

* **Common output line.** $\mathcal F=\{u v^\top:v\in L\}$, with nonzero $u\in W$ and an $l$-dimensional subspace $L\subseteq\mathbb R^k$. Require some such $Y$ with $\operatorname{im} Y\cap L\ne0$.
* **Common input line.** $c=l$ and $\mathcal F=\{u v^\top:u\in W\}$ for a fixed nonzero $v\in\mathbb R^k$. Require some such $Y$ with $v\in\operatorname{im}Y$.

For $l=1$ with $c>0$ in (1) both tests coincide. The remaining tests ask for special preimages **inside** the private cells. Closing a strict comparison can change the answer.

### Realizing a pair of factors

It suffices to find
$$
 X\in\mathcal C,\qquad XY=D,\qquad\operatorname{im} X=I
$$
for an admissible $Y$. Indeed $G$ must send $Y$ to $B$ and satisfy $AG=X$. Map the columns of $Y$ to those of $B$. This identifies $\operatorname{im}Y\cap\ker X$ and $\operatorname{im}B\cap\ker A$ by the common kernel of $D$. Complete the identification to an isomorphism of the two kernels. Their sums with the column spans now correspond. On the remaining complement lift a common basis of a complement of $J$ in $I$ through $X$ and $A$. This gives the desired invertible extension, as in [the rectangular orbit lemma, Appendix B](../../../../drafts/gauge-floors.tex).

Take $E=(\operatorname{im}Y)^\perp$ of dimension $l$. For a generic choice of $Y$ the map $H\mapsto H|_E$ is injective on $\mathcal S$. Here generic means that only zeros of finitely many nonzero polynomials need be avoided. To see existence choose one vector detected by a surviving nonzero $H$ at each step, and keep only the matrices vanishing on all the chosen vectors. In at most $p$ steps the kernel is zero. These vectors are independent and can be extended to a basis of $E$. Use the full minors of the columns $H P_E$ viewed as flattened matrices, clearing the denominator of $P_E=I_k-Y(Y^\top Y)^{-1}Y^\top$. Thus the good set meets every open set of private inputs. Every pair of chosen private words has an open neighborhood of strict preimages because the books are finite and distinct.

Given $XY=D$, all additions to $X$ with columns in $I$ vanishing on $\operatorname{im}Y$ are allowed. These are precisely maps $E\to I$ extended by zero. On these additions the $p$ functionals from a basis of $\mathcal S$ are independent by injectivity. Match their values to those of a relatively interior point of the cell. This proves feasibility, with strict slack on every comparison not identically tight. The affine hull of the feasible extensions has exactly the $f$ equality restrictions besides $XY=D$ and the image constraint **into** $I$.

The remaining rank test is that $\operatorname{pr}_W X|_E$ have row rank $c$. Its image ranges over an affine space of $c\times l$ matrices of codimension at most $f$. If this affine space contains one such matrix, some feasible extension also has that rank. Interpolate a small distance from the slack solution toward a preimage of the full-rank point in the affine hull. Keep the inequalities and avoid the finitely many minor zeros. This proves the claim for $c=0$ and reduces the other cases to a bounded-rank argument.

### The rank obstruction

For clarity here is the required real case of the [affine Flanders bound and its equality cases](https://arxiv.org/abs/1504.01986), with a proof. In a space of $c$ by $l$ real matrices, $1\le c\le l$, an affine subspace with no full-row-rank member has codimension at least $l$. At codimension $l$ it is linear and consists of all matrices with one fixed nonzero left null vector, or, only when $c=l$, with one fixed nonzero right null vector.

Let the largest rank be $s<c$. Normalize a maximal-rank member by row and column basis changes to the block diagonal with $I_s,0$. Write a direction as $\left(\begin{smallmatrix}A_0&B_0\\ C_0&D_0\end{smallmatrix}\right)$. Along the corresponding line, for small nonzero $t$ the Schur complement
$$
 tD_0-t^2 C_0(I_s+tA_0)^{-1}B_0
$$
vanishes. In particular $D_0=0$, $C_0B_0=0$ and $C_0A_0B_0=0$. Let $b$ be the dimension spanned by the column images of all $B_0$. In the kernel of the $B_0$ projection every $C_0$ vanishes on this span, by applying the second identity to a sum of two directions. Counting the image and kernel separately bounds the dimension by
$$
 b(l-s)+s^2+(c-s)(s-b)=cs+b(l-c)\le sl\le(c-1)l .
$$
At equality $s=c-1$, and the kernel count is tight. Hence every direction with just the upper-left block arbitrary is available. Adding these directions to the third identity gives $C_0 M B_0=0$ for every $M$. Thus each direction has $C_0=0$ or $B_0=0$. If there is one with $B_0\ne0$, adding it shows all have $C_0=0$. Otherwise all have $B_0=0$, possible at equality only when $c=l$ or $s=0$. In the first case of a common left null vector, or in the square case of a common right null vector, the entire affine space equals that linear space by dimension. At $s=0$ it contains just zero and has the stated form when equality holds.

By this argument, failure for a generic choice requires $f=l=p$. Hence every comparison is constant on $\operatorname{aff}\mathcal C$ and $\mathcal C$ is that entire affine space. There is no hidden strict condition left on the extension. Moreover projecting the extensions to $W$ must lose none of the $l$ equality restrictions. In the domain $\operatorname{Hom}(E,I)$ a relation survives this projection only if its normal takes values in $W$. Thus every $H|_E$ in $\mathcal F$ must take values in $W$. Unless the original $H$ already do, one can avoid this by choosing $E$ containing a vector witnessing a nonzero component in $J$, a nonzero-minor condition compatible with the earlier generic tests. For such $W$-valued $H$, the part on $\operatorname{im}Y$ contributes zero since $XY=D$. The rank-deficient affine space at equality must contain zero. The prescribed inner products must therefore all be zero, proving (1).

In that case the rank obstruction would force the restricted space of normals into one of the common-line forms by orthogonal complementation. Unless all original images lie in one line, the matrix obtained by horizontally stacking the $H$ on a basis of $\mathcal F$ has rank at least two. Its restriction to generic $E$ retains rank at least two when $l\ge2$, by putting two witnessing vectors in one such $E$. The same argument for the **vertical** stack rules out a common input line unless the original row spaces lie in a common line. Each test is a nonzero minor on some $E$. Nonempty polynomial open conditions hold simultaneously on a dense set, so one can impose both tests along with injectivity. At $l=1$ the dimensions in (1) already force both forms. Dimensions give equality with the displayed spaces in the two exceptional types.

### Resolving the exceptions

In the output-line case $u^\top X$ has to vanish on $\operatorname{im}Y+L$. It cannot be zero because $X$ is onto $I$. This is possible precisely when the two subspaces intersect nontrivially, since their dimensions sum to $k$. Choose such a nonzero functional, extend it to $c$ independent functionals annihilating $\operatorname{im}Y$, and use those as the $W$ coordinates of $X$, in a basis with first coordinate $u^\top$. Use the prescribed $J$ component on $\operatorname{im}Y$ and extend that component freely. This gives image $I$. In the input-line case $\operatorname{pr}_W X$ has kernel exactly $\operatorname{im}Y$ since $c=l$. Annihilating $v$ is equivalent to membership there. If true take any isomorphism $E\to W$ and prescribe the $J$ component as before. Either construction satisfies the whole weight cell, including ties.

These are reduced feasibility tests, not a general efficiency claim. In the first type test one full-rank $Y$ with $\det(PY)=0$, where $P$ is an $r$-row matrix of rank $r$ with kernel $L$. In the second type test full rank of $Y$ with all $(r+1)$-minors of $[Y\ v]$ zero. Include every priority comparison. With rational data, real-algebraic feasibility and sample points suffice. For two independent columns the output-line test is one quadratic equality and the input-line test can also be expressed by one linear combination of the two columns equaling $v$. In the generic cases one can simply enumerate rational trials for the open conditions and full-rank extensions on rational data after linear feasibility. Each search terminates by density on the proven branch. This last prescription gives no polynomial bit bound.

### A sharp family for two requests

For any $l\ge1$ let $k=l+2$, $m=k+1$, and $A$ include $\mathbb R^k$ as the first coordinates. Let $B=[e_1,e_2]$. Write $s=e_{k-1}$ and $t=e_k$ in the input space. Use
$$
 U=e_1s^\top+e_2t^\top+3 e_m e_1^\top,\qquad
 U_{j,\pm}=e_1s^\top+e_2t^\top\ \pm e_3 e_j^\top
                      +2e_m(s+t)^\top,\quad 1\le j\le l.
$$
Give $U$ first priority. Each private book has its center ($s$ or $t$) and four neighbors obtained by adding $\pm\epsilon s$ or $\pm\epsilon t$, with $0<\epsilon<1$. Use the same books at every weight. The total transmitted index cost is $\lceil\log_2(2l+1)\rceil+6$ bits. All weight squared norms are 11. The projected span has dimension $l$. Winning at $U$ requires and suffices that $X_{3j}=0$ for the first $l$ columns. Its cell is visible in $I^k$.

If both centers win, the last two rows of the private preimages form a strictly diagonally dominant two-by-two matrix, by the neighbor comparisons. Hence $X_{3j}=0$ for those first $l$ columns together with $XY=D$ forces the **entire** third row of $X$ to vanish. This contradicts image $I$. At $U$, each private neighbor increases that task's error from zero to $\epsilon^2$. At a competitor the last output coordinate of either center is 2 and each neighbor has squared error at least $\epsilon^2$ on its own task. Thus ignoring the factor cells predicts both errors zero, whereas the exact first optimum is
$$
 \begin{cases}
 +\infty,& b<0,\\
 \epsilon^2,&0\le b<\epsilon^2,\\
 0,&b\ge\epsilon^2 .
 \end{cases}
$$
Indeed use $Y=[e_1,t]$ or $[s,e_1]$. Send these two columns to $e_1,e_2$ respectively by a permutation $G$ sending the remaining one of $s,t$ to $e_3$. Complete the permutation arbitrarily. Then $X=AG$ satisfies the required ties. The private preimage $e_1$ rounds uniquely to the neighbor toward zero and the other preimage is its center. The orthogonal inner witnesses even have condition number one. Thus neither the ambient tie rule nor the loss obstruction can be dropped at $p=l$. For $p<l$, the weight cell test first and the all-budget finite output scan afterwards are sufficient. This is a restricted deterministic part of [Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).
