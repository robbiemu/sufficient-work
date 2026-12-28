# When both private matrices have more columns than their rank

The equal-rank isoclinic frontier holds with **arbitrary private widths for \(p\le4\)**, for every common angle and budget. It also holds in explicit regions for every larger \(p\). These deductions extend the statements audited in the accompanying review. They use only the fixed-axis entrywise lower bound and the given attainment construction. [Audited statement](../../axes/isoclinic.md) · [Review](review.md)

## A private coordinate deletion

Let \(T\) be a real rank-\(p\) partial isometry, with \(n>p\) columns and entrywise excess \(\delta=\|T\|_{1,e}-p\). Its row and column norms are at most one, and \(\sum T_{ij}^2=p\). For a unit \(u\in\ker T\), change its sign so a largest coordinate is \(u_j=a>0\). If

\[
\|u\|_1\le1+2a,
\tag{1}
\]

the orthogonal reflection in the normal \(u+e_j\) sends every row vector \(z\perp u\), viewed as a column, to \(z-z_j(u+e_j)/(1+a)\). The \(j\)-th coordinate becomes zero. The other coordinates gain at most \(|z_j|\sum_{i\ne j}|u_i|/(1+a)\le|z_j|\) in absolute sum. Deletion preserves all row inner products and weakly decreases each row's absolute sum. Repeating leaves \(p\) orthonormal columns whenever a suitable null vector exists at every step.

If \(p\le3\), any \(p+1\) columns have a dependence with a unit null vector supported there. Its largest magnitude \(a\ge1/\sqrt{p+1}\) satisfies \(\sum_{i\ne j}|u_i|\le\sqrt{p(1-a^2)}\le1+a\). Thus arbitrary private widths are allowed for the equal-rank law and for the smaller flat task in the unequal-rank law whenever its rank is at most three. This is the transpose of the repository's simultaneous compression argument. [Compression theorem](../../axes/compression.md)

## A simple bound valid in every rank

For \(\tau=1/\sqrt2,\ \beta_0=\sqrt2-1\), every such \(T\) with \(\delta\le\beta_0\) admits repeated deletions. Entries with magnitude \(>\tau\) occur in distinct rows and columns. Write \(g\) for their number, \(H\) for their absolute sum and \(E\) for the absolute sum elsewhere. Since \(p\le H+\tau E\), we have \((1-\tau)E\le\delta\), hence \(E\le2\tau\).

If \(g<p\), the unmatched squared mass is at least \(p-g\ge1\) and at most \(\tau E\le1\). Equality forces \(g=p-1\), every matched entry to have magnitude one, and precisely two other nonzeros of magnitude \(\tau\). After removing the unit positions the remaining rank is one, so the two entries share a row or a column. A private rotation or a permutation puts the matrix into \(p\) columns without increasing any row cost.

Otherwise choose \(p\) matched private columns \(J\) and one extra column. They support a nonzero null vector \(w\). The equations \(Tw=0\) on the distinct matched rows give

\[
\tau\sum_{j\in J}|w_j|\ \le\ E\|w\|_\infty\ \le\ 2\tau\|w\|_\infty.
\]

The one remaining coordinate of \(w\) has magnitude at most \(\|w\|_2\). Thus normalizing \(w\) gives (1). The lower cost after a deletion permits iteration.

## A stronger bound and rank four

For every \(p\ge4\) put

\[
D_p=\frac{\beta_0(3p-1)}{(p-1)(1+2\beta_0)} .
\tag{2}
\]

Every rank-\(p\) partial isometry with \(\delta\le D_p\) admits repeated deletions. In particular \(D_4>2\beta_0\). Here is a proof that treats an arbitrary number of extra private coordinates.

For a unit \(u\in\ker T\) write \(a=\|u\|_\infty\). For every unit \(z\perp u\),

\[
\|z\|_1-1\ \ge\ \beta_0\sum_i \frac{|u_i|}{a}z_i^2 .
\tag{3}
\]

This is immediate if \(\|z\|_1\ge\sqrt2\). Otherwise its largest magnitude is \(t>1/\sqrt2\) at \(j\). Set \(v=\sqrt{1-t^2}\) and \(y=\sum_{i\ne j}|z_i|\ge v\). Orthogonality gives \(|u_j|t/a\le y\), so the sum on the right before multiplication by \(\beta_0\) is at most \(ty+v^2\). At \(y=v>0\),

\[
\frac{t+v-1}{tv+v^2}=\frac{2t}{(t+v)(1+t+v)}\ge\beta_0.
\]

For larger \(y\), the left side of \(t+y-1\ge\beta_0(ty+v^2)\) grows at rate one and the right side grows at rate \(\beta_0t\). For \(v=0\), orthogonality makes the weighted sum vanish. This proves (3).

Let \(q_j=\sum_iT_{ij}^2\). For any nonzero row of norm \(r\le1\), multiply (3) on its normalized direction by \(r^2\), and use \(r\|z\|_1-r^2\ge r^2(\|z\|_1-1)\). Summing rows gives

\[
\delta\ge\beta_0\sum_j (|u_j|/a)q_j .
\tag{4}
\]

Choose \(J\) to be the \(p+1\) largest \(q_j\). Write \(h=\sum_{j\notin J}q_j\) and \(y^2=\min_{j\in J}q_j\). If \(y=0\), there is a zero column to delete. Otherwise \(\sum_J(1-q_j)=1+h\). Column lengths give \(\delta\ge\sum_j(\sqrt{q_j}-q_j)\). On \(J\) each term is at least \(y(1-q_j)/(1+y)\). Outside \(J\) it is at least \((1-y)q_j/y\). Hence

\[
\delta\ \ge\ \frac{y^2+h}{y(1+y)} .
\tag{5}
\]

If \(\delta\le D\) and \(D\ge2/3\), this implies \(h\le Dy+(D-1)y^2\le2D-1\). The quadratic is increasing for \(0\le y\le1\) under that condition.

Choose a unit dependence \(u\) on \(J\). Failure of (1) would imply \(1+a<\sum_{i\ne j}|u_i|\le\sqrt{p(1-a^2)}\), so \(a<(p-1)/(p+1)\). Equation (4) and \(\sum_J(1-q_j)=1+h\) imply

\[
\delta\ge\beta_0\left(\frac{\|u\|_1}{a}-1-h\right)
>\beta_0\left(\frac{2p}{p-1}-h\right).
\]

Use \(D=D_p\ge 3\beta_0/(1+2\beta_0)>2/3\) in (5). Failure would then force \(\delta>\beta_0[2p/(p-1)+1-2D_p]=D_p\), a contradiction. Every deletion preserves rank and weakly decreases \(\delta\), proving the claim. For \(p=4\), \(D_4>2\beta_0\) follows from \(\sqrt2-1<5/12\). These constants are sufficient. Their optimality remains open.

As a check on the deletion assumption, the unit vector \(u=(6,6,6,6,5)/13\) fails (1). The first four rows of the reflection taking \(e_5\) to \(-u\) form a rational orthonormal basis of its perpendicular hyperplane for which the entrywise excess exceeds \(2\beta_0\). Low excess supplies a suitable null vector even when the support exceeds four. [Rational examples and weighted inequalities](check.py)

## Consequences for the budget

Let \(F_p(b)\) denote the previously attained normalized deterministic curve. At a fixed configuration the actual second excess is at least the entrywise excess of \(T_2=C_2/d_2\) in its oriented coordinates. Thus \(b\le D_p\) permits reduction of the second private width to \(p\) in the algebraic lower bound. The common output coordinates and the first product stay fixed during this argument. The original padded plane construction attains the bound for the supplied \(A,B_i\). For the unequal-rank theorem the same argument applies on the smaller flat task at such second budgets, with the source's least-eigenspace hypothesis for attainment.

For two equal-rank flat products, the reflected argument also proves the deterministic curve at every \(b\) with \(F_p(b)\le D_p\). Any putative improvement there would have first actual excess below this threshold, so its first private width could be compressed and the reflected lower bound applied. These two intervals cover every budget precisely when the symmetric point on the candidate curve is at most \(D_p\). That point is \(p\beta/2\) for even \(p\), and \(((p-1)/2)\beta+f(\phi/2)\) for odd \(p\). Rank four has symmetric point \(2\beta\le2\beta_0<D_4\) for every angle. Arbitrarily high ranks meet the condition at sufficiently small positive \(\phi\). Whenever the whole deterministic frontier follows, its two-mode conditional chord follows by averaging.

At \(\phi=\pi/4\), the separate trace-norm commutator bound gives the exact conditional chord for arbitrary widths and all ranks. Equality in its derivation forces equality in the column nuclear triangle estimate in each task because all multipliers are positive. For a normalized partial isometry with column lengths \(r_j\), this entails \(\sum r_j=p=\sum r_j^2\). Every \(r_j\) is zero or one. The \(p\) unit columns are orthonormal, so the deterministic equality cases are exactly the same \(p+1\) grid points as in the supplement. Compactness of the orthogonal axes and continuity of the entrywise lower bounds exclude limiting attainment at nongrid chord points. This argument applies even when the common inner gauge ranges over an unbounded set. [Stability bound](../../axes/stability.md#a-sharp-cost-certificate)

The complete both-wide frontier for arbitrary larger ranks and angles is still open here. For example, \(p=5,\phi=\pi/4\) leaves an interval around the symmetric point uncovered by (2). The exact chord at this angle gives a strict deterministic lower separation at nongrid budgets but does not evaluate the missing arc. For other angles with a remaining interval, an expected-budget lower bound cannot in general be deduced from only the two deterministic end regions because a mode may use an interior configuration.
