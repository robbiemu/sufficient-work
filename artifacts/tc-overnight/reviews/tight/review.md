# Independent review of attainment with exactly one common basis

**Verdict — supports the equivalence and its addenda.** This Codex model review checked [tight routing](../../shared/theory/tight-routing.md) at `2c7b233d`, its [checker](../../shared/theory/check_tight_routing.py) and [output](../../shared/theory/check_tight_routing.txt) on checkout base `40977a9`. The [input manifest](inputs.sha256) pins the revisions. I used the [slot-count result](../../shared/theory/routing-count.md) and [assembly argument](../../shared/theory/routing-assembly.md) at the revisions covered by the [earlier review](../slot-count/review.md).

The claim concerns **two or more** distinct large classes, all sharing the same $k$ columns, with nonempty pairwise disjoint remainders. The width is a positive integer, each stacked large height is at least $k$, both tasks occur in every row and positive masses factor locally in each large class. The [decoder](../../shared/theory/forest.md#contract) has fixed routing and freely designed real books. Generic attainment at all budgets at or above the second floor holds exactly when both conditions below hold.

* Each class taller than $k$ separates the tasks between its common and extra columns with one side of size one.
* No small neighborhood of size $k$ inside the union contains an extra column of a tall class.

The successful generic set is in the full large mean space and works for every small target. Books may change with the budget. A failed test gives open sets of failure **and** success for the simultaneous guarantee. In particular it does not imply failure almost everywhere.

## Sufficiency and the role of the common basis

Every group attains equality in (C). This supplies the strict-budget infimum for arbitrary data and generic attainment at both lexicographic endpoints. At positive prices maximal combined rank gives rank $k$ after projection. Consequently the stacked left factor is injective in every class and preserves the rank of the common private restriction. If all common projections have rank $k$, one global change makes the common dictionary the identity. Every remaining occupied column is then determined exactly once. Those coordinates must be computed before column weighting. Disjoint extras ensure this construction scales to any finite number of classes.

At height $k$ the common minor is generically nonzero and independent of price. In a passing tall class let $X,Y$ denote fully scaled common and extra columns. The price matrix is $aXX^\top+bYY^\top$ with $a,b>0$.

* At width one, losing $X$ makes a leading direction a positive eigenline of $YY^\top$ orthogonal to $X$. The smaller Gram of $Y$ generically has full rank and simple spectrum. Conditional on such $Y$, the forbidden $X$ lie in finitely many hyperplanes for all prices together.
* For a single extra, generically $[X,Y]$ has rank $k+1$. A lost common direction is the remaining eigenline in that range. Projecting its eigenvector equation orthogonally to $\operatorname{span}X$ forces orthogonality to $Y$. Now use the finitely many positive eigenlines of $XX^\top$ and condition on $X$. Either argument permits ties within the retained plane.

For $|T\cap U|<k$, the slot-count codimension estimate is at least $1+k-|T\cap U|\ge2$, since $|U_J|=k+\sum_{i\in J}d_i$. One price variable still leaves a null projection to data. On $U$ every annihilating row is determined by its common coordinates, and each common row extends uniquely by the displayed system (1) in the subject. Thus surjectivity onto $T$ implies independence on $T\cap U$ in the fixed dictionary. For allowed $k$-sets inside $U$ only constant columns occur. Assigning square common blocks to the identity and completing each tested set separately proves that each minor is a nonzero rational function. Clearing denominators and taking a finite product suffices. Free outside slots complete all smaller restrictions simultaneously by the same argument. The shared row interpolation can now fit arbitrary targets.

## Crossing checks and the moving budget

Write $t=\lambda-1$ and the active priced block as
$$
 \begin{pmatrix}G(t)&tg\\tg^\top&b(t)\end{pmatrix}.
$$
At the center and at both $t=\pm1/100$, the [independent replay](check.py) verifies $G(t)-b(t)I\succ0$. The least eigenvalue $a$ lies in $[0,b(t)]$ and is simple by restriction to the retained coordinates. Its line is $(-u,1)$ with $(G(t)-aI)u=tg$. For common columns $(W^\top,z)^\top$ the projected coordinates are $W+uz^\top$ in the row frame $[I,u]$. Taking actual top rows adds a left factor $(I+uu^\top)^{-1}$ of positive determinant, equal to identity at the center. Since $\det W=0$ the tested determinant in this frame is linear in $u$.

This gives a check of the signs away from one without approximating eigenvectors. Multiply the determinant by the positive $\det(G(t)-aI)$. The result uses $\operatorname{adj}(G(t)-aI)tg$ in place of $u$ and is affine in $a$ for these one- and two-dimensional retained blocks. Testing $a=0,b(t)$ certifies its sign for the actual eigenvalue. All ten label choices give opposite signs at the two prices.

At one, $u'=(G(0)-b(0)I)^{-1}g$. The projected second excess is the sum over task two of $(v_{\rm last}-u^\top v_{\rm top})^2/(1+\|u\|^2)$ and has derivative $-2g^\top u'$. The active derivatives for the displayed task order are

| Block | Gap determinant | Common minor derivative | Second excess derivative |
|---|---:|---:|---:|
| Mixed extras | 5 | $-2/5$ | $-8/5$ |
| Mixed common | 40 | $3/5$ | $-7/5$ |
| Separate tasks | 103 | $-18/103$ | $-56/103$ |

Task reversal negates the minor derivative and preserves the slope of the second excess. A nearby price lowers the second loss, so the crossing budget strictly exceeds the second floor. The anchor axes are retained near one, the padded axes are omitted, and all other classes can fit exactly with full common rank. Under perturbation, continuity on a short closed price interval preserves the endpoint signs, gaps, full projected ranks and strict floor inequality. An interior root gives incompatible common ranks. This argument needs another large class for comparison.

At that root use the relaxed projected second loss as $B$, including $R_2$. A feasible prediction at the relaxed first value must attain priced equality since the price is positive. It therefore spends exactly $B$ and has the unique projected large predictions and exact small targets. Incompatibility rules this out. Approximation under (C) gives the infimum.

## A three-class small-row check

A forbidden small row with passing tall classes requires $k\ge2$ and contains a tall class's sole extra. Some common slot is missing. In the mixed-common block, treating the first and last columns as the actual common pair changes the denominator to six. The middle column's coefficient on the last common column vanishes with derivative of magnitude $1/10$ before undoing column scales. Any required extra copies can be prescribed independently in the other classes. A bijection fixing the present common slots exists even if several extras come from one other class.

For example, use $k=4$, common task-one slots $a,c,b,d$ and separate task-two slots $x,y,z$. Take one column per private word. Use heights $5,4,4$ with scalar output rows and conditional task-one weights $1/4$ each. In the first class use the mixed-common block in order $a,x,c$ with the two anchors $b,d$. The private dictionary in common coordinates at one has $x=-e_1/2$. Choose $y=e_1$ and $z=e_3$ through the other classes. On $T=(d\mid x,y,z)$ the other three columns are independent and $2x+y=0$. The absolute determinant derivative is $1/20$ because undoing the task-one column scale halves the coefficient. Target one at $x$ and zero elsewhere violates that relation. Independence on a short closed interval bounds the dependence coefficients at every nearby root. Hence this contradiction survives simultaneous perturbation of all tables and small targets. The three-class example also has a successful dictionary on the same support. At parameters $0,\ldots,6$ its 35 ordered Vandermonde minors are all positive.

## Quantifiers and endpoints

For fixed positive excess $e$, rank and injectivity failures at maximizing planes are invariant under a common positive dilation of all large means. On a generic ray each of the finitely many candidate prices has a unique projector tuple and second excess $s^2 e_j$ at scale $s$. A zero $e_j$ cannot hit $e$, and each positive $e_j$ gives at most one $s$. The event in mean space is measurable by compact exhaustion using orthogonal projectors, price bounded away from zero, continuous maximizing-trace equality and either rank minors or unit kernel witnesses. Apply Fubini to the indicator at $sA$ on bounded boxes and $1\le s\le2$. Almost every fixed dilation has a null preimage, and any such dilation is invertible. Zero excess uses the generic endpoint assertion. Ambient almost-everywhere statements can be vacuous when feasibility itself is lower-dimensional. A fixed total budget with table-dependent residual variance need not be a fixed excess.

At the full-spark example all columns of a class span its reference plane. For a sequence tending there and normalized prices tending to a priority endpoint, any subsequential plane limit maximizes priority. Nearby priority maximizers converge to the reference plane by uniqueness at the example when there are at least $k$ priority columns. With fewer, choose a continuous completion of the independent priority columns. The optimizer's secondary gain dominates that of this comparison plane by weighted optimality or lexicographic selection. The limit therefore retains every secondary column too. Compactness gives uniform control over all prices including both endpoints. Every required common and small minor persists by continuity.

A concrete check uses $k=2$, classes $(a,y\mid x)$ and $(a,z\mid x)$, and tall height three. In the first class use $a=e_1,y=e_2,x=(1,1,\delta)$ with equal first-task weights $1/2$ and second weight one. In the other use $a=e_1,x=(1,1,0),z=(1,2,0)$. When task two has priority, the plane spanned by $x$ and $(0,\delta,-1)$ retains $x$ but projects $a$ onto its line. The secondary optimum keeps $h=(1,-1,0)$ with $x$. On $x^\perp$ the secondary eigenvalues are $1/2$ and $\delta^2/[2(2+\delta^2)]$. For $\delta>0$ the interior plane is spanned by $h$ and $(1,1,v)$ where
$$
  \lambda=\frac{v}{2(\delta-v)(2+\delta v)},\qquad 0<v<\delta .
$$
The eigenvalues straddling $1/2$ are $\delta/[2(\delta-v)]$ and $\delta v/[2(2+\delta v)]$. The endpoints use $v=0,\delta$. In the common basis the extra is $(-1,2/(2+\delta v))$, uniformly approaching $(-1,1)$ as $\delta\to0$. This illustrates why priority alone is insufficient. The replay checks 27 interior spectra and six endpoint choices.

The exceptional width-one example has excesses $(2,1)$ and second excess floor zero. Orthogonality defeats the generic guarantee even on a passing support. The finite source construction recovers each conditional target by selection probability $1/(2n_t)$ times amplitude $2n_t$. A compatible joint randomized index rule can draw the conditional law of the indices given the resulting observed factors. This allows repeated observations under the [information constraint](../../shared/theory/source-rank.md#decoder-and-information-constraint). More restrictive encoders can exclude these tables.

## Replay and scope

The supplied and [independent outputs](check.txt) reproduced under Python 3.11.15 with its standard library. The independent script imports no subject code. It also checks 15,804 ordered task strings collapsing to 1,314 count patterns including the two height cases, and recovers 18 target columns under a dependent joint law. Run from the project root.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
r=artifacts/tc-overnight/reviews/tight
s=artifacts/tc-overnight/shared/theory
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
python3.11 -B "$s/check_tight_routing.py" | diff -u "$s/check_tight_routing.txt" -
```

This settles simultaneous generic attainment for the specified common-basis supports in the fixed-routing vector-codebook regime of the [project's OP4 discussion](../../../../drafts/gauge-floors-op4-notes.md). The [GaugeFloors criterion](../../../../records/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md) still asks for fixed-grid alignment, rounding laws and clipping behavior. General tight overlaps and optimized index assignment remain open here. A useful next test would allow different common bases along a chain of tight overlaps and check whether the local crossing conditions still suffice.
