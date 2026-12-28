# Independent review of joint nearest words on rectangular factors

**Verdict.** I support the sufficient rank tests in [private words](../../shared/theory/private-words.md) and the classification for $p\le l$ in [rectangular cells](../../shared/theory/rectangular-cells.md), including the all-budget obstruction. I found no counterexample under the stated assumptions. The exact revisions and context files are pinned in [inputs.sha256](inputs.sha256). This is an independent Codex proof audit with a separate Python 3.11.15 standard-library [replay](check.py).

The encoder sees both batches and may use a different unrestricted real invertible inner transform for each triple. Each triple uses **one** transform. The model fixes finite books, Frobenius distances, priorities, unchanged outer axes and decoded product losses. Public books cost decoder storage and index fields. The [two-menu plan](../../plans/private-menus.md) charges the actual words and scales once for the weight and separately for the inputs. No decoder field for $G$ is required.

## The two rank tests

Write $B=CD$ with $C$ of full column rank $r$ and $D$ of full row rank. A row in the row space of $B$ is uniquely $zD$. Consequently the projected private differences $J_tQ$ represent the linear forms on all allowed input matrices $YD$. If they are independent, prescribing each signed margin fixes a consistent linear system. If they are dependent, **at least one** strict sign pattern is impossible. A dependence makes a nonzero linear combination of the signed improvements constant. The coefficient signs and their opposites would force this constant to take both signs. Some individual patterns can still work.

On $GC=0$ the weight functionals are represented by $A^\top H_iP$, since a matrix in this kernel equals its product on the right with $P$. Independence makes their evaluation map onto. Surjectivity on the smaller space of [shears](../../shared/theory/shear.md) implies surjectivity here. The block $G\mapsto GC$ is onto by full column rank. Hence the combined map at $Y=C$ has a nonzero full minor. A segment from any strict private point to $C$ changes only $kr$ rows of this minor, giving degree at most $kr$. Strict comparisons survive on an interval at the initial endpoint. Among $kr+1$ distinct points one therefore keeps full row rank. This also forces the chosen $Y$ to have rank $r$.

At this $Y$, prescribe $G_0Y=C$ and match the weight inner products to the selected $U$. For any competitor $U'$ the squared distance gap equals $\|U'-U\|_F^2$ because the cross term vanishes. A basis of the original difference span suffices. An invertible extension $G_1$ of $Y\mapsto C$ exists. The determinant along the second segment is nonzero at 1 and has degree at most $k$. The same interval argument gives an invertible witness. With rational data the initial strict point, extension, interval endpoints and trial points can all be rational. The operation counts concern field arithmetic after the specified preprocessing. Bit growth, private feasibility and optimization need separate accounting.

At $r=0$ all private inputs are zero and their comparisons are constant. At $r=k$ the projection $P$ is zero, so the first independence test can pass only with an empty list of weight comparisons. If both batches repeat one common input column and the same column alternatives in the same order, each squared distance is multiplied by the batch width. Positive widths then exclude mixed private choices even at ties.

The replay uses $A=I_3$ and $B=[e_1,e_1]$. Both variable weight rows have only a second coordinate, chosen from $(0,1)$ and $(-3,1)$ respectively. The private books are $(-2e_1,0)$ and $(-e_2,e_2)$. For a common column $(x,y,0)^\top$ the first system loses rank at $x=0$. With selected row entries $u,v$, use

$$
G(t)=
\begin{pmatrix}
(1-uy)/x & u & 0\\
-wy/x & w & 0\\
0 & 0 & t
\end{pmatrix},
\qquad w=(1-t)v-2t .
$$

Then $G(t)(x,y,0)^\top=e_1$ and $\det G(t)=tw/x$. Every first endpoint is singular. Even $t=1/3$ is singular for $v=1$ while the weight inequalities remain strict. The check rejects eight deficient first systems and 28 singular positive trials and verifies 196 strict witnesses covering all 16 masks.

**Limit at an isolated private tie.** Take $A=I_2$, both inputs $e_1$, and the following weight and private books in priority order. Private words are columns.

$$
U_d=\begin{pmatrix}1&0\\ -2&d\end{pmatrix},\quad d=1,2,\qquad
\left[\begin{pmatrix}1\\1\end{pmatrix},\begin{pmatrix}-1\\1\end{pmatrix}\right],\qquad
\left[\begin{pmatrix}-1\\-1\end{pmatrix},\begin{pmatrix}1\\-1\end{pmatrix}\right].
$$

The weight test passes. Both first private words require $y=G^{-1}e_1$ to have first coordinate zero. Since $y\ne0$, this forces $G_{22}=0$. Swapping the coordinates realizes both private ties with $U_1$. But $U_2$ requires $G_{22}>3/2$. At second budget 4 the only passing outputs use $U_2$ and the first word of the second book. Their pairs are $(0,4)$ and $(20,4)$. The first pair requires the impossible combination, whereas $G=\operatorname{diag}(-1,2)$ attains the second. Thus admitting a private boundary point alone can give a false optimum.

The weight test is also only sufficient. The replay realizes eight strict masks with $A=I_3$, $B=[e_1,e_2]$, weights $I,I+e_1e_1^\top$ and both private books $(-e_3,e_3)$ even though the projected weight difference vanishes.

## The threshold and the equality cases

Here $B$ has independent columns. Use the notation of [rectangular cells](../../shared/theory/rectangular-cells.md). Projecting the comparison normals onto $I$ preserves the linear terms only. Retaining the original squared norms is necessary even for $A=0$. A common positive slack implements strict comparisons. Averaging feasible witnesses for slack on individual inequalities gives slack on every inequality that can be slack. Thus the everywhere-tight normals determine the relative affine hull.

For rank-$r$ private input $Y$, the conditions $XY=AB$ and $\operatorname{im}X=I$ give the required common transform. The map $Yz\mapsto Bz$ identifies the intersections with the kernels of $X$ and $A$ by $z\in\ker(AB)$. Extend on the kernels, which have equal dimension. Their sums with the respective input spans have codimension $c$. Lifts of one basis of $I/J$ supply the last $c$ matched directions. This also handles deficient $AB$.

Each successive detecting vector cuts the surviving difference space by at least one dimension. For $p\le l$ some $l$-plane $E$ therefore detects all projected differences. A nonzero minor after clearing the Gram denominator of the projector gives a dense open set of full-rank $Y$ with this property for $E=(\operatorname{im}Y)^\perp$. It meets the strict private cells because each contains a neighborhood of its word. Matching the weight functionals to a slack point leaves exactly $f$ independent equalities in the affine hull of extensions. Project **that affine hull** to $\operatorname{Hom}(E,W)$. Its codimension is at most $f$. A full-rank point there suffices by interpolation from the slack point, avoiding the zeros of a nonzero minor. When $c=0$, $XY=AB$ already forces $\operatorname{im}X=I$ inside the cell.

### Independent check of the affine rank bound

At a maximal-rank member of rank $s<c$, normalize the nonzero block to $I_s$. For a direction with blocks $A_0,B_0,C_0,D_0$, the first three Schur complement coefficients give $D_0=C_0B_0=C_0A_0B_0=0$. If $b$ is the dimension of the span of the images of the $B_0$, the projection onto $B_0$ has dimension at most $b(l-s)$. In its kernel, polarizing $C_0B_0=0$ forces $C_0$ to kill that whole span. The dimension is at most

$$
b(l-s)+s^2+(c-s)(s-b)=cs+b(l-c)\le sl\le(c-1)l .
$$

At equality $s=c-1$ and the kernel fills its entire allowed space. In particular all pure upper-left directions occur. Varying them in the cubic identity gives $C_0MB_0=0$ for every $M$. A nonzero image vector of $B_0$ can be sent anywhere by $M$, so each direction has $B_0=0$ or $C_0=0$. Summing two directions with opposite nonzero blocks rules out mixing these possibilities. A common left null vector follows if all $C_0$ vanish. If all $B_0$ vanish, equality requires $c=l$ or $s=0$. In the square case there is a common right null vector. The normalized base point has the same null vector and dimensions force the whole linear space. For $s=0$ equality requires $c=1$ and the space is zero.

The replay examines 15,054 affine spaces in sizes $2\times2$ and $2\times3$, at codimensions $l-1$ and $l$. Free reduced-echelon entries and nonpivot offsets range over $\{-1,0,1\}$ and $\{0,1\}$ respectively by size. Polarization of each two-row minor tests singularity on the entire sampled space. All 11 singular spaces have codimension $l$ and the stated forms. The dimension argument covers arbitrary real spaces.

### Why only the two line tests remain

Failure forces $f=p=l$ for $c>0$. Then every comparison is constant on the affine hull, which is the whole cell. Every equality must survive projection to $W$, so every restricted normal is $W$-valued. A nonzero $J$ component would survive on generic $E$. The prescribed part on $\operatorname{im}Y$ contributes zero to the $W$ comparisons. The rank bound forces the projected affine space to contain zero, hence every equality constant is zero.

The orthogonal complements of the two extremal spaces give the two forms of restricted normals. For $l\ge2$ any rank-two witness of the horizontal or vertical stack fits in some $E$. The corresponding nonzero minors and the injectivity minor can be imposed simultaneously by taking their product after clearing denominators. At $l=1$ a failure requires $c=1$, when both forms coincide.

* For the common output line, a nonzero $u^\top X$ must annihilate $\operatorname{im}Y+L$. This is possible precisely when $\operatorname{im}Y\cap L\ne0$. Extend that functional to $c$ independent ones annihilating $\operatorname{im}Y$.
* For the common input line, $c=l$ makes $\ker(\operatorname{pr}_W X)=\operatorname{im}Y$. The required vector $v$ must belong there. Any isomorphism from $E$ onto $W$ then works.

In both cases extend the $J$ component from the prescribed products. This proves necessity and sufficiency with the actual private priority predicates.

For a check that distinguishes the two forms, include $\mathbb R^4$ into $\mathbb R^5$ with $B=[e_1,e_2]$. Put $e_5e_1^\top$ ahead of $\pm e_3e_1^\top,\pm e_4e_1^\top$. These normals share the input line of $e_1$. The exact preimage $Y=[e_3,e_4]$ fails the membership test. Moving the last pair to $\pm e_4e_2^\top$ breaks the shared input line. The permutation sending $(e_1,e_2,e_3,e_4)$ to $(e_4,e_3,e_1,e_2)$ now realizes that same $Y$ with all weight comparisons tied.

**Priority check.** Include $\mathbb R^3$ into $\mathbb R^4$, take $B=[e_1,e_2]$ and use $e_4e_1^\top$ ahead of $\pm e_3e_1^\top$. The winning cell requires $X_{31}=0$, hence $e_1\in\operatorname{im}Y$. Use private books

$$
(e_2-e_3,-e_2-e_3,e_2+e_3),\qquad
(2e_2+2e_3,2e_3,2e_2).
$$

For the first words to win, the last two coordinates $(a,b)$ of column one and $(d,h)$ of column two satisfy $a\ge0$, $b\le0$, $d,h\ge1$. Membership of $e_1$ requires $ah-bd=0$, forcing $a=b=0$. The replay realizes this with $Y=[e_1,2e_2+2e_3]$. Putting the second word of the first book ahead of its first word forces $a>0$ and removes every such witness. Closing the strict comparison would give the wrong answer.

## All budgets and scope

In the sharp family all weight squared norms are 11. The first-priority cell sets the first $l$ entries of row three to zero. If both centers win, the determinant of the last two rows of $Y$ is at least $(1-\epsilon/2)^2-(\epsilon/2)^2=1-\epsilon>0$. The product equality then kills the whole third row, contradicting surjectivity onto $I$. At $U$ each neighbor costs $\epsilon^2$. At a competitor a center costs 4 and a neighbor costs $\epsilon^2+4(1\pm\epsilon)^2$. Removing only the impossible zero pair leaves the two minimal pairs $(\epsilon^2,0)$ and $(0,\epsilon^2)$, both realized by the stated permutations. Thus negative budgets are infeasible, $[0,\epsilon^2)$ costs $\epsilon^2$, and the optimum drops to zero at $\epsilon^2$. The check covers $l=1,2,3,4$ and $\epsilon=1/5,1/2,9/10$, including 1,800 triples and 192 corners.

The [group staircase](../../shared/solver.md) transfers at fixed decoded private words with Cartesian, disjoint output groups once every retained mask is realizable. Taking the union over admitted pairs requires exhaustive coverage or separate exclusions. Weight-dependent private books require checking the actual triples. The rectangular result adds singular and tall factors to the [earlier independent-request setting](../../shared/theory/nearest-rounding.md). The obstruction uses ties after projection. It leaves the earlier invertible square threshold intact.

This establishes a deterministic finite-book part of the [settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General books beyond the threshold, arbitrary dependent private boundary tuples, correlated rounding and other rate models remain open here. No model inputs, numerical coverage, timing or external references were checked. The isolated-tie example suggests testing which weight masks survive when private equality constraints force a lower-dimensional span.

## Reproduction

Run from the project root. The [transcript](check.txt) records the exact expected output.

~~~sh
set -o pipefail
audit=artifacts/tc-overnight/reviews/rectangular
(cd "$audit" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$audit/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$audit/check.py" | diff -u "$audit/check.txt" -
~~~
