# Least rank for universal clipping in a linear family

In the [two-recipe model](shear.md), which low-rank weight changes can realize **every** choice of clipping? The answer has a universal lower test and a matching construction when one rank check passes. It permits arbitrary dense supports. A single failed suffix test can have little bearing on the answer. The [post hoc application](../../plans/linear-rank.md) reuses earlier successful certificates and tests the remaining cases separately.

## Statement and precheck

The input has weight $A\in\mathbb R^{m\times k}$, combined calibration inputs $B=[B_1\ B_2]$ of rank $b$, and two fixed weight words per group on $g$ nonempty disjoint groups. The group difference $H_i$ is extended by zeros. Use one **real linear subspace** $\mathcal S$ of changes, fixed before specifying the desired mask. Each member satisfies
$$
 Z^2=0,\qquad ZB=0,\qquad \operatorname{rank}Z\le s .
$$
Use $G=I+Z$, nearest by group to $AG$, ties favoring the first word. A different $Z\in\mathcal S$ can be chosen for each requested mask. No norm bound is imposed. All original activation columns, clipping rules and payloads are unchanged. Charge the weight and both activation words, including scales. No decoder transform is sent.

For $g\ge1$ let $s_*$ be the least positive integer $s$ satisfying
$$
       s\le\min(\lfloor k/2\rfloor,k-b),\qquad s(k-s)\ge g .                 \tag{1}
$$

* If none exists, no such linear family realizes every mask, even with ties. Otherwise **every** successful family has maximum rank at least $s_*$.
* To attain the bound, choose $V\in\mathbb R^{k\times s_*}$ with independent columns and $B^\top V=0$. Take $P\in\mathbb R^{k\times(k-s_*)}$ with columns a basis of $\ker V^\top$. Form the $g$ flattened response rows
$$
                 P^\top A^\top H_i V.                                    \tag{2}
$$
If independent, the least rank is exactly $s_*$. The same conclusion follows from a successful test on any subspace of these changes, including disjoint supports. It suffices to try one frame. A failed test alone is inconclusive.
* For fixed $B$ and any such frame the test passes outside the zero set of a nonzero polynomial in freely chosen $A,H_i$ with the indicated supports. This assertion does **not** give a frequency for weights whose clipped words depend on the weights. For those use the actual words in (2).

The row-count variant takes $g=m$. With $m=4864,k=896$, 5 gives only $4455$ coordinates and 6 gives $5340$. If $b\le64$, (1) returns 6. With $m=k=896$ it returns 2. With $m=128,k=896$ or $m=896,k=4864$ it returns 1. On 64-row tiles it returns 1 for all these shapes.

## Proof

The signed decision in group $i$ is positive exactly when $(TZ)_i>d_i$, where $(TZ)_i=\langle AZ,H_i\rangle_F$ and $d_i$ is half the squared distance to word one minus half the squared distance to word zero at the original weight. If $T$ has deficient row rank, take $w\ne0$ annihilating its range. Both opposite sign patterns on the support of $w$ would force $w^\top(TZ-d)$, a constant, to be simultaneously nonnegative and nonpositive, with at least one inequality strict. This also covers the one-sided tie rule. Thus $g\le\dim\mathcal S$ is necessary.

Here we apply the known square-zero dimension theorem of [Sweet and MacDougall, Linear Algebra and its Applications 431 (2009)](https://doi.org/10.1016/j.laa.2009.03.048). A space of square-zero matrices of maximum rank $r$ has dimension at most $r(k-r)$. Below is a self-contained argument over the reals. Since an image lies inside its kernel and every kernel contains the columns of $B$, both $r\le k/2$ and $r\le k-b$ are necessary. This proves the lower assertion regardless of how $\mathcal S$ was selected.

For sufficiency take $Z=P M V^\top$ with arbitrary $M\in\mathbb R^{(k-s_*)\times s_*}$. The two zero products follow from $V^\top B=0$ and $V^\top P=0$. All such $Z$ have rank at most $s_*$. The rows in (2) represent $T$ in $M$ coordinates. Solve the linear system with right side $d+\sigma$ for any choice of signs $\sigma_i\in\{-1,1\}$. This gives an exact strict construction. For the generic claim assign a separate matrix-unit position in (2) to each group, possible by (1). Use only one output row in each group and choose the corresponding row of $AP$ and $H_i V$ to be the two coordinate vectors giving that matrix unit. Full column rank of $P,V$ permits both choices. Hence some maximal minor is a nonzero polynomial.

### Dimension argument

If $r=0$ there is nothing to prove. Choose a maximum-rank member $X$ and a basis of sizes $r,h=k-2r,r$ in which $X_{13}=I$ and all other blocks vanish. This is possible by extending a basis of the image to one of the kernel and choosing preimages. Every $Y\in\mathcal S$ anticommutes with $X$, by squaring $X+Y$. Therefore
$$
             Y=\begin{pmatrix}D&F&C\\0&J&H\\0&0&-D\end{pmatrix}.
$$
Every $(r+1)$-minor of $X+tY$ vanishes. Taking the first block of rows and last block of columns, and adding one middle row and one middle column, the linear coefficient is a signed entry of $J$. Hence $J=0$.

Write $\mathcal D$ for the space of possible $D$. Each $D^2=0$ and all pairs anticommute. They can be made simultaneously strictly upper triangular. In fact any product longer than the dimension of $\mathcal D$ vanishes by expanding in a basis, interchanging adjacent factors and using repeated factors. If the space is nonzero, the image of a longest nonzero product contains a common null vector. Quotient by its span and induct. In the zero case use any basis. Apply this basis change to the first and last blocks simultaneously.

The space of possible pairs $(F,H)$ has dimension at most $rh$. Indeed $Y^2=0$ implies $DC-CD+FH=0$, whence $\operatorname{tr}(FH)=0$. The map $(F,H)\mapsto F-H^\top$ is therefore injective on this linear space, since $F=H^\top$ forces $\|F\|_F^2=0$. The kernel after projecting to $(D,F,H)$ consists of top-right blocks $C$ commuting with every element of $\mathcal D$, again by anticommutation. Its dimension is at most $r^2-\dim\mathcal D$. To see this take a diagonal matrix $L$ with distinct entries. The commutator $D\mapsto LD-DL$ is injective on strictly upper triangular matrices. For a commuting $C$, $\operatorname{tr}(C(LD-DL))=0$ by cycling. The trace pairing is nondegenerate, giving the count. Summing the three bounds yields $r^2+rh=r(k-r)$.

## Geometry, limitations and checking

For a single-row group, independence in (2) means independence of the products of the two projected row vectors, each regarded as a matrix by taking their outer product. An output with $H_i V=0$ can never be moved in this frame. With support restricted to a left set $L$ and a disjoint right set $R$, $H_{i,R}=0$ prevents **every** change in that row's preference, even if the rank cap is lifted. A zero left weight or $H_{i,R}^\top$ in the column space of $B_R$ has the same effect for individual rows. These are failures of entire support classes. Dropping a dependent activation column when testing a null space is legitimate only if the remaining columns span it on the permitted coordinates.

For example use $k=3$, two rows of $A$ equal to $e_1^\top,e_2^\top$, and $B$ with columns along $e_1$. With differences $e_3^\top$ in both rows and $V=e_3$, the responses form $I_2$ and rank one suffices. Change both differences to $e_1^\top$. Every allowed $Z$ kills $e_1$, so neither comparison can move. The counts in (1) are unchanged. Thus the dimension criterion alone gives no assurance.

This is a bound on the rank of the **entire linear family**. Unions chosen after knowing an individual mask, nonlinear families, the size of the perturbation and a norm bound on its inverse are different questions. An example with two rows in width two makes the distinction concrete. Take $B=0$, $A=I$, differences $e_1^\top$ on row one and $e_1^\top$ on row two. Put both comparison midpoints at the original rows. Then the two responses are the first column of $Z$. Any prescribed first column $(a,b)^\top$ with $b\ne0$ occurs in the rank-one square-zero matrix with second column $-(a/b)(a,b)^\top$. All strict signs are attainable by this nonlinear union even though (1) fails for a single space.

On dyadic inputs the checks in [the finite arithmetic implementation](../linear_rank.py) choose free rows numbered $j=1,2,\ldots$ in pivot order, assigning $j^h$ to column $h=1,\ldots,s$. Any first $s$ such rows make an invertible scaled Vandermonde array over the rationals. Enforce $B^\top V=0$ by solving on a pivot minor. Use these first $s$ free rows as pivots for $V^\top P=0$ and assign the remaining rows of $P$ the identity in order. No matrix of irrational basis vectors is needed. Computation modulo a small prime certifies nonzero rational minors when every denominator used is invertible. Check the column constraints, the pivot inverses and the actual response minor. For $k\le8192$, at most $k$ products of residues below $65521$ sum to less than $2^{46}$, safe for signed 64-bit sums. The original response determinant uses the [checked block routine](../shear_rank.py) and retains its arithmetic assumptions.

At fixed $s$ a basis of the activation columns and pivot selection cost $O(k r_0^2)$ arithmetic for $r_0$ supplied columns after removing repeats. With the sparse pivot representation for $P$ the projections cost $O(mks)$, and constructing a selected square response minor for individual rows takes $O(m^2)$ operations. Dense factorization then costs $O(m^3)$ with $O(m^2)$ workspace. For an actual pattern add triangular solves, basis application and rounding, or exact rational reconstruction and verification with its own bit costs. The lower bound concerns rank, not those runtime costs. Minimizing the dimension of a perturbation does not imply that it is well conditioned or cheap to find.
