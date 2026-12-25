# When exactly $k$ common slots suffice for every budget

Take two large classes $S_i=C\cup E_i$ with exactly $k$ common slots $C$. Write $d_i=|E_i|>0$. Call a class tall if its stacked output height $r_i$ exceeds $k$. A class of height $k$ always keeps its whole output space. The proof also allows three or more large classes if they have the **same** common set $C$ and pairwise disjoint $E_i$. Put $U=\bigcup_i S_i$.

Use the [slot-count model and notation](routing-count.md#model-and-precheck), including $k\ge1$, $r_i\ge k$, fixed positive locally factored masses on the large classes and freely designed real books. Both tasks occur in every active row. Slots count individual columns of private words. Generic means outside a Lebesgue null set in the full rectangular space of large-class mean tables at these masses. Restrictions on a source or its encoder can invalidate this interpretation.

## The test

With no small rows, the independent value $L(B)$ is **attained at every $B\ge b_2$ for generic data if and only if** every tall class passes the following test.

* All $k$ common slots belong to one task and all $d_i$ extra slots to the other.
* $\min(k,d_i)=1$.

Thus for $k>1$, a tall class needs exactly one extra column of the task absent from $C$. At width one it can have any number of columns of the opposite task. Classes of height $k$ impose no task test.

For example, let $k=2$ with both classes tall and write first-task slots before a bar. The pair $(a,b\mid x),(a,b\mid y)$ passes. Adding a second extra column to one class, giving $(a,b\mid x,z),(a,b\mid y)$, removes the generic guarantee even though both common columns still belong to the first task. The third example in the table below explains why.

If small rows are present, add one condition. **No small neighborhood $T$ of size $k$ contained in $U$ may include an extra slot of a tall class.** The resulting test is necessary and sufficient with one generic set working for all small-row targets. On failure there is even a nonempty open set in the full data space, including the small targets, with an unattained infimum at some $B>b_2$ depending on the data.

Every nonempty group $J$ of these classes has union size $k+\sum_{i\in J}d_i$. Thus (C) holds throughout, and no pair has the spare slot of (C+). The [reviewed slot count](../../reviews/slot-count/review.md) gives the exact infimum for arbitrary data above the floor, generic attainment at the floor and at most finitely many exceptional budgets for generic data. The issue here is removing **all** those exceptions at once. Even when the test fails, an open set of tables succeeds at every budget. Also, for any fixed excess allowance $B-R_2$ the relaxed value is attained for almost every table where the relaxation is feasible. We prove these distinctions below.

## How the common columns fix the private words

Write $A_i$ for the row-scaled means and $F_i=A_i\operatorname{diag}(\sqrt{\beta_{ic}})$ for the fully scaled columns. Write $H_{it}=F_{it}F_{it}^\top$ using the task submatrices. At positive price $\lambda$ let $P_i$ be a top $k$-plane projector of $H_{i1}+\lambda H_{i2}$. Generic data give rank $k$ for $P_iA_i$ at all positive prices. A positive price charges both errors. Equality in the priced bound forces the projected predictions on each class and the means on all small rows, provided the planes are unique. This follows by first fixing each column space and using the unique least-squares projections, then maximizing the priced trace.

For any chosen rank-$k$ projected stacks, if one common restriction has rank $k$ and another has smaller rank, assembly is impossible. Each left factor must be injective, and hence preserve the rank of the same $k$ private columns. If every common restriction has rank $k$, choose the common private columns as the identity in a fixed order. The other columns in $U$ are now uniquely fixed by
$$
                P_i A_{i,C}\, Z_{E_i}=P_i A_{i,E_i}.                \tag{1}
$$
The left factors absorb this change of basis and the row scalings. Column weights can be used to check rank **within** a class. Formula (1) uses the original column coordinates because weights on a common slot can differ across classes.

### Why the two counts work

Drop the class subscript. At height $k$, $P=I$ and the common square matrix is generically nonsingular. In a tall class passing the test, write $X=F_C$ and $Y=F_E$. The priced matrix has the form $aXX^\top+bYY^\top$ with $a,b>0$.

* If $k=1$, a leading unit vector perpendicular to the common column would be a positive-eigenvalue eigenvector of $YY^\top$ orthogonal to $X$. Generically the positive spectrum of $YY^\top$ is simple. For fixed such $Y$, finitely many hyperplanes exclude the bad $X$ at **all** prices.
* If $d=1$, generically $[X,Y]$ has rank $k+1$. The range of the priced matrix is the column span of $[X,Y]$. Within this span the chosen top plane has a one-dimensional orthogonal complement. If $PX$ loses rank, a nonzero vector $w$ of $\operatorname{span}X$ perpendicular to the top plane lies on that last eigenline. The eigenvector equation gives $Y^\top w=0$ since the single column $Y$ lies outside $\operatorname{span}X$. Thus $w$ is a positive-eigenvalue eigenvector of $XX^\top$. For generic $X$ these lines are finite and exclude only a null set of $Y$.

Simplicity here follows for rectangular matrices from the discriminant of the smaller Gram, nonzero at a rectangular diagonal example with distinct positive entries. Fubini gives the stated exclusions. In both cases the fixed task split makes the relevant eigenlines independent of price.

### Small rows and endpoints

The [endpoint argument](routing-count.md#endpoint-planes) supplies assembly for both lexicographic solutions on one generic set under (C). For positive prices and $|T\cap U|<k$, the bound (2) of the [slot count](routing-count.md#how-many-exceptional-coordinate-tuples) is at least
$$
                  1+k-|T\cap U|\ge2
$$
for every nonempty group of kernels tested outside $T$. The same price incidence argument therefore works for this target alone. Generically the annihilator of the extended kernels projects onto all coordinates of $T$ simultaneously for every positive price. With invertible common restrictions its rows on $U$ are exactly the span of the rows in (1) with the common identity appended. This follows by determining each restriction from its common coordinates. Hence the occupied columns $T\cap U$ are independent.

The remaining allowed $T$ consist of $k$ columns in $U$ from $C$ and height-$k$ classes only. Their coordinates in (1) are constant in price and generically independent. Indeed one can assign their extra columns to complete their common columns to a basis by choosing the square common matrices of those classes equal to the identity and the other columns freely. Clearing denominators gives the nonzero minor test. Finitely many such tests hold simultaneously. Slots outside $U$ can now be chosen to complete every small row at once by the finite product of nonzero minors argument. Interpolate the small targets. This proves sufficiency, with the [assembly algorithm](routing-assembly.md) also available.

## Three local obstructions

Suppose a tall class fails the task or size test. We construct a simple zero of a common determinant at price one. A zero persists near that price on an open set of data. Use fully scaled columns $F$. In each row of the table, order the active coordinates as the retained axes first and the omitted axis last at price one. For example the first row has common column $(0,1)^\top$. Parentheses list individual columns. A star allows either task. Interchanging tasks reverses the slope.

| Case | Common columns | Extra columns | Task labels in that order | $h$ | $\det(G-hI)$ | Slope |
|---|---|---|---|---:|---:|---:|
| Extras meet both tasks | $(0,1)$ | $(2,1),(2,-1)$ | $*,1,2$ | 3 | 5 | $-2/5$ |
| Common columns meet both tasks | $(2,0,1),(-2,0,1)$ | $(1,3,0)$ | $1,2,*$ | 2 | 40 | $3/5$ |
| Separate tasks with $k,d\ge2$ | $(2,0,1),(3,0,0)$ | $(-2,0,1),(1,3,0)$ | $1,1,2,2$ | 2 | 103 | $-18/103$ |

The active priced matrix at one is $\operatorname{diag}(G,h)$ in block form, with $G-hI$ positive definite. The three $G$ are respectively
$$
            [8],\qquad \begin{pmatrix}9&3\\3&9\end{pmatrix},
            \qquad \begin{pmatrix}18&3\\3&9\end{pmatrix}.
$$
The slope is the price derivative of the determinant of the **first retained rows** of $P F_C$ on this block. To see it, let $g$ be the top part of the last column of $H_2$. In this active block the bottom unit eigenvector at one is the last axis. Differentiating its eigenvector equation gives top derivative $-(G-hI)^{-1}g$. The eigenvector is smooth locally by the implicit function theorem, since $G-hI$ is invertible and unit normalization fixes the last coordinate near that axis. Thus the derivative of the retained rows of $P F_C$ is
$$
                 (G-hI)^{-1}g\,(\text{last row of }F_C).
$$
In the second example $g=(-2,0)^\top$ and $(G-2I)^{-1}g=(-7/20,3/20)^\top$. The retained common columns at one are $(2,0)^\top$ and $(-2,0)^\top$. Their second coordinates both have derivative $3/20$, giving determinant slope $3/5$. All three determinants vanish at one, with rank short by one.

Use the remaining common slots as anchors of length ten on distinct new retained axes, and set unused extra columns to zero. Pad zero rows to the actual height. This needs only $k+1$ rows and preserves the simple crossing up to order and a nonzero constant factor. Any prescribed positive masses work by undoing the two scalings. In every other class choose independent common columns and zero extras. Those classes have rank $k$ on the common columns throughout a neighborhood of price one.

For each tall class the gap after the top $k$ persists on a short closed price interval around one and under small perturbations of **all** mean entries. Projectors vary continuously there by compactness and uniqueness. The first $k$ rows on the selected axes still give coordinates on the moving plane, since this restriction is invertible at the center. The common determinant has opposite signs at the interval ends, which persist after perturbation. At an interior zero the class still has full projected rank, and its common restriction disagrees in rank with another class. Height-$k$ classes have the constant projector $I$ throughout.

Take $B$ equal to the relaxed sum of second losses at this price, including $R_2$. Since $g\ne0$, the chosen plane at the center fails to be invariant under $H_2$ and hence is strictly suboptimal for the second task alone. This strict inequality persists on the interval and under perturbation. Thus $B>b_2$. The chosen predictions minimize the relaxed priced sum $D_1+\lambda D_2$ and use exactly $B$, so their first loss is $L(B)$. Positive-price equality forces every optimizer of value $L(B)$ to use just these predictions, which cannot be assembled. By (C) the infimum nevertheless equals $L(B)$.

## When a small row supplies the obstruction

Assume all tall classes pass the first test. A forbidden $T$ includes a tall extra $x$ and lies in $U$ with $|T|=k$. Both tasks occur, so $k\ge2$. The class containing $x$ has only this one extra. Choose $c\in C\setminus T$ and $a\in C\setminus\{c\}$. For this class use the second example above with the columns listed as $a,x,c$ in that order, and anchors for the rest of $C$. The starred label is the task of $a$. Interchange both task labels if $a$ belongs to the second task. At price one the retained minor on $a,c$ equals six, so the actual common columns stay invertible. The minor with $x$ replacing $c$ changes sign. In fully scaled active coordinates the coefficient of $c$ in the expression of $x$ in the basis $a,c$ has derivative of absolute value $1/10$. Undoing column scales multiplies it by a positive constant.

Fix the private identity on $C$. In the other classes choose all columns in a $k$-plane with independent common columns. Make $T\setminus\{x\}$ copy the coordinates of $C\setminus\{c\}$ bijectively, keeping common slots fixed. This is possible by (1) using arbitrary unscaled extra columns in those planes. Thus the actual dictionary determinant on $T$ changes sign, with all common minors still invertible. At the root the other $k-1$ columns of $T$ stay independent, forcing $x$ to be their linear combination. Give the small row a nonzero target at $x$ and zero at those other columns. It cannot interpolate. The contradiction persists for nearby targets and data, since the coefficients in this dependence stay bounded by independence on a short closed interval. The same positive-price argument yields an unattained infimum strictly above the second floor.

## Quantifiers and boundary cases

**A fixed excess budget.** Under (C) the slot-count proof gives finitely many candidate bad positive prices and unique maximizing planes at all positive prices for almost every table. Scaling all large means by $s>0$ preserves the prices where rank or the sufficient injectivity tests fail and multiplies each corresponding projected second excess by $s^2$. Thus for fixed $B-R_2>0$ and almost every starting table only finitely many $s\in[1,2]$ can give such a candidate at the requested excess. The candidate event is measurable. It asks for positive price, maximizing projectors, a prescribed second excess and a rank or injectivity failure. Express failure by vanishing minors or normalized kernel witnesses and maximality by equality with the continuous top eigensum. Taking bounded closed boxes with price bounded away from zero gives a countable union of compact projections. Fubini and invertibility of each dilation give a null event at the fixed excess. The lexicographic endpoints already work generically, including zero excess whenever feasible. This argument applies in particular when $R_2$ and $B$ are both fixed. A budget selected from the table can hit a crossing.

**An open set of success even when the test fails.** Choose one global private dictionary with every $k$ columns independent, for instance columns $(1,t,\ldots,t^{k-1})^\top$ at distinct real $t$. Take each large table $A_i$ to be its restriction embedded isometrically into the first $k$ axes. Every positive price and both lexicographic endpoints select that plane uniquely. These choices stay uniformly close to those planes for nearby data, including prices tending to zero or infinity.

For the last assertion take a convergent sequence of data tending to this example and pass to a subsequence of projectors and normalized prices. At positive finite limiting price use uniqueness. At an extreme price, call the dominant task priority. There exist priority-maximizing planes converging to the original plane. With at least $k$ priority columns this follows by uniqueness at the original table and compactness. With fewer, complete their independent span continuously to dimension $k$ by adjoining fixed vectors of the original plane. Any optimizer for a positive priority weight and a positive secondary weight has secondary gain at least that of this comparison plane, since the comparison maximizes priority. The same holds at the lexicographic endpoint. The limit thus maximizes priority and retains all secondary columns. Together the columns span the original plane. This proves the uniform claim. The common minors and all occupied small-row independence tests in (1) persist for all prices and endpoints in an open neighborhood. Keep any slots outside $U$ at their original dictionary values.

**Exceptional data even for a passing test.** For $k=1$ take common first and separate second slots, both heights two. Use fully scaled columns $(1,0),(0,2)$ on one class and $(2,1),(2,-1)$ on the other. At price one the two top directions are the second and first axes respectively. The common projections have ranks zero and one. The excess losses are $(2,1)$ and the second excess floor is zero. At $B=R_2+1$ the first infimum $R_1+2$ is unattained. The exceptional orthogonality excluded in the width-one proof really matters.

## Replay and scope

[Exact checks](check_tight_routing.py) · [Expected output](check_tight_routing.txt). From this directory with Python 3.11 and its standard library run

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B check_tight_routing.py | diff -u check_tight_routing.txt -
```

The checks compute the gaps and derivatives using rational arithmetic for both task orders and both starred choices, the small-row replacement, the exceptional losses and the partition of 1,314 local count patterns with $1\le k,d\le6$. The proof handles arbitrary sizes. The examples are mean tables under a fixed index law. They need no assumption of zero conditional variance. To realize an arbitrary rectangular table, first draw the prescribed indices. Choose a task uniformly, then a column uniformly in its routed word. Place the corresponding unscaled mean times $2n_t$ in the first column of the source weight and the first basis vector in the chosen private column. Set all remaining source entries to zero. This preserves the means and has finite second moments. The decoder still uses the original three fields.

The argument relies on the common basis fixing every coordinate in (1). For general tight supports, different overlaps can determine different parts of a basis. Which such supports force a projected minor to stay nonsingular as the price varies?
