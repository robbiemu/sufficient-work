# Constructing nearest-factor witnesses and testing the remaining cells

Use the finite books, invertible $A$, distortions and bit counts of the [nearest-rounding note](nearest-rounding.md). The first section implements its evaluation test. The other sections give exact budget tests for arbitrary widths when the weight book varies along one output line, and for all weight books in width two. Apart from the strict constructions, ties in these tests are either favorable or resolved by a fixed priority order within each book. A nearest cell uses strict comparisons against higher-priority words and weak ones against the rest. Use all weak comparisons for favorable ties.

## Deterministic recovery under the evaluation test

Fix one candidate triple and axes, with independent targets $D=[d_1,d_2]$. Write $V=[v_1,v_2]$ and let $H_i$, $1\le i\le p$, be a basis of the span $\mathcal S$ of the weight differences.

1. For $p\le k-2$, repeatedly solve for a surviving nonzero $H\in\mathcal S$ vanishing on all the vectors chosen so far. Add any standard coordinate vector $e_j$ with $H e_j\ne0$. When no matrix survives, extend the list to $k-2$ independent vectors. These span a passing $E$. For $p=k-1$, $k\ge3$, first try all $e_j$ and $e_j+e_\ell$ for a vector $e$ with $\operatorname{rank}[H_i e]_i\ge2$ and use it as the first vector. These probes detect every nonzero homogeneous quadratic by recovering its square and cross coefficients, hence detect any nonzero two-row, two-column minor. If this fails, the common-line case below applies. Otherwise continue as before.
2. Given any passing $E$, compute a basis $Y_0$ of $E^\perp$ and consider $Y(z)=V+z(Y_0-V)$. Use the $2k+1$ trials $z=j r/(2k+1)$, $1\le j\le2k+1$. Take $r$ to be the minimum of one and the following positive ratios over competing private words $w$ in either book, using the corresponding column $t$ and only positive denominators.
$$
 \frac{\|w-v_t\|^2}{4\langle (Y_0)_t-v_t,w-v_t\rangle}
$$
   All comparisons then hold strictly since the squared-distance margin decreases by at most half its value at zero. Test full row rank of the $2k+p$ linear equations in $X$
$$
 XY(z)=D,\qquad \langle X,H_i\rangle_F=\langle U,H_i\rangle_F.
$$
   At $z=1$ the equations have full row rank. The first $2k$ are independent, and any combination of the $H_i$ in the span of these rows vanishes on $E$. Thus a full minor is a nonzero polynomial of degree at most $2k$, since only $2k$ rows depend on $z$. Some trial must pass, giving independent columns and a solution $X_0$ with strict weight margins.
3. Construct an invertible $X_1$ sending the selected columns to $D$ by completing both pairs to bases. Try $X_0+s(X_1-X_0)$ at $s=j r'/(k+1)$ for $1\le j\le k+1$. For $r'$ use the minimum of one and $\|W-U\|_F^2/(4\langle X_1-X_0,W-U\rangle_F)$ over positive denominators. These trials preserve all strict weight comparisons and the private inputs. The determinant is nonzero at one and has degree at most $k$. A passing trial gives $G=A^{-1}L^\top X$.

For $p\le k-1$ in the passing cases above, one candidate needs
$$
 O\big(Mk^2(p+1)+k(m_1+m_2)+k^5\big)
$$
real field operations and comparisons. Reduce each difference against an incremental basis at cost $O(k^2(p+1))$. The optional quadratic probes use $O(k^2)$ rank tests on $k$ by $p$ arrays. Recomputing each surviving kernel uses at most $k^2$ rows and $p$ columns for at most $k$ steps. Each trial of the stacked equations costs $O(k^4)$ by elimination, and each determinant costs $O(k^3)$. Forming the products from dense factors and recovering $G$ fit these bounds. The counts assume access to the real entries of the candidate and books, including the specified axes. They exclude acquiring or transmitting real data, choosing an output-optimal triple and axes, and the growth of precision or bit lengths. The recovery itself uses only rational operations and comparisons on rational data.

## What can obstruct a given pair of preimages

For fixed independent columns $Y$ and $D$ with $r$ columns each, take $X_0Y=D$, and let $P$ project onto $\operatorname{im}(Y)^\perp$. Write $H_j=W_j-U$ over competitors and
$$
 c_j=\tfrac12\|H_j\|_F^2-\langle X_0-U,H_j\rangle_F.
$$
The weight tests on an addition $Z=ZP$ are $\langle Z,H_jP\rangle_F\le c_j$, with the prescribed strict signs. Before imposing invertibility these are feasible exactly when
$$
 \sum_j \lambda_j c_j\ge0
 \quad\text{for all}\quad
 \lambda\ge0,\quad \sum_j\lambda_j=1,\quad \sum_j\lambda_j H_jP=0,
$$
with strict inequality if any strict row gets positive mass. This is the linear theorem of alternatives for weak rows. For mixed signs check the vertices of the displayed polytope. When the tests pass one can subtract a common small positive margin from all strict right sides while preserving every vertex inequality. This proves sufficiency by the weak case. The empty polytope imposes no tests.

In particular a failed strict test requires a **nonzero** nonnegative combination of weight differences with row space in $\operatorname{im}(Y)$, hence of rank at most $r$. A zero combination of matrices would leave a strictly positive sum of squared distances. Strict feasibility permits the invertible interpolation above. For a nonempty feasible set of additions with weak comparisons, invertibility requires and suffices that $\det(X_0+Z)$ is not identically zero on its affine hull, since the feasible set contains a nonempty relatively open subset of that hull. The next two reductions avoid this extra determinant check.

## All books varying along one output line

Suppose all weight differences have image in $\mathbb R a$ for a fixed unit vector $a$. This covers the first possible failure of the evaluation test when $k\ge3$ and $p=k-1$. The book can have any size. Fix a candidate and let
$$
 x=X^\top a,\qquad h_t=a^\top d_t,\qquad z_t=Uv_t .
$$
The left test is simply $x$ in the Euclidean nearest cell of $U^\top a$ among the $W^\top a$. This follows by cancelling the identical components perpendicular to $a$ in all weight comparisons. Require $x\ne0$ by splitting on the sign of a nonzero coordinate.

**Reduction to sections.** For independent targets, choose independent vectors
$$
 y_t\in P_t,\qquad x^\top y_t=h_t, \tag{1}
$$
where $P_t$ is the chosen private nearest cell. These and the left test suffice. The prescribed map on $\operatorname{im}(Y)$ sending $y_t$ to $d_t$ identifies its intersection with $x^\perp$ with the corresponding intersection with $a^\perp$. Extend this restricted map to an isomorphism $x^\perp\to a^\perp$. If some $h_t$ is nonzero, complete the extension with $y_t/h_t\mapsto d_t/h_t$. This agrees with both prescriptions by taking differences with multiples of that column. If all $h_t$ vanish, complete using any pair of vectors with $x$ and $a$ inner products one, respectively. This yields invertible $X$ with $X^\top a=x$.

When the targets are proportional, relabel them just for the section test with a nonzero target first and put $d_2=\rho d_1$ for the signed ratio $\rho$. Replace the two cells by the single set $P=\{y\in P_1:\rho y\in P_2\}$, impose $h_2=\rho h_1$ and require one nonzero $y$ with $x^\top y=h_1$. The same extension works. This includes $\rho=0$. If both targets vanish, check zero in both private cells and use any invertible weight input strictly near the chosen word.

**Linear branches.** These section tests give a finite union of systems of linear equalities and strict or weak inequalities in $x,h$. Here are details for lower-dimensional faces and ties. Reject an empty cell or intersection $P$ first. Its closure $C$ is obtained by weakening the strict signs, as seen by interpolating toward any feasible point. Use a finite polyhedral representation
$$
 C=\operatorname{conv}\{p_i\}+\operatorname{cone}\{r_j\},
$$
including both signs of lineality generators, with a nonempty point list. Such a representation can be found by quotienting out lineality and enumerating vertices and extreme rays, or by homogenizing the inequalities. The lists can be large.

* At a level $\ell$ strictly between the infimum and supremum of $x^\top y$ on $C$, the section meets the relative interior. For the lower comparison require some $x^\top p_i<\ell$ or some $x^\top r_j<0$. Reverse these tests for the upper comparison. Interior points on both sides exist by interpolation, hence there is a relative interior point at the level.
* At a lower endpoint require $x^\top p_i\ge\ell$ and $x^\top r_j\ge0$. Enumerate exactly which inequalities are equalities, including at least one point. Reverse at an upper endpoint. The corresponding equality generators give the exposed face $F$. Retain it if it meets the original strict conditions. Then all of its relative interior meets them, since a valid weak inequality tight at a relative interior point is tight throughout the face. This branch also covers a functional constant on $C$.

For an endpoint the span of the allowed section is the span of its face generators. For an interior level of a full-dimensional cell the span is all space if $\ell\ne0$ and $x^\perp$ otherwise. Two sections admit independent choices exactly when each span is nonzero and their sum has dimension at least two. Otherwise a zero span or a common line prevents independence. Conversely, if every nonzero pair is collinear, fixing one nonzero vector in each section puts both sections in the same line. Thus when both are endpoints the test uses only the listed generators. If either is interior and $k\ge3$, check just the other for a nonzero span. In width two, independence of the targets excludes $h_1=h_2=0$, and a section at a nonzero level contains no vector in $x^\perp$. This again suffices when either is interior.

For a single possibly lower-dimensional $P$ from proportional requests only a nonzero vector is needed. At an endpoint test its generator span. At an interior level the section has dimension $\dim C-1$, so the only further rejection is $\dim C=1$, $0\in\operatorname{aff}C$ and $\ell=0$. Indeed on that line the strict interior test makes the functional nonconstant.

These branches involve finitely many fixed face tests and linear comparisons of $x,h$. One may recover vectors by linear feasibility on the chosen sections, excluding a zero vector or a previously chosen line by a finite split on nonzero coordinates or minors. If one section spans a line, choose there first. If both span at least two dimensions, any nonzero first choice works. At fixed axes ordinary linear feasibility now suffices per branch. For a finite menu of axes, retain the attainable loss pairs and take the smallest first component among those passing the budget.

## Free axes on the common-line branch

Eliminate $x$ by linear projection, keeping strict comparisons where required. Write $\mathcal H$ for one resulting convex piece in $h=(h_1,h_2)^\top$. Fix a sign choice and let $H$ be the Gram matrix of $(s_t c_t)_{t=1,2}$. Write $\alpha_t=a^\top z_t$, $z'_t=z_t-\alpha_t a$ and let $K$ be the Gram matrix of the two $z'_t$.

For $k\ge3$ the following test is exact for simultaneous **upper bounds** $B_1,B_2$. It uses a positive semidefinite matrix of order five, independent of width. Seek $h\in\mathcal H$ and a real $2\times2$ matrix $Q$ with
$$
 \begin{pmatrix}
 H&h&Q\\
 h^\top&1&0\\
 Q^\top&0&K
 \end{pmatrix}\succeq0,\qquad
 H_{tt}+\|z_t\|^2-2(\alpha_t h_t+Q_{tt})\le B_t\quad(t=1,2). \tag{2}
$$

Necessity follows from the Gram of $d_1,d_2,a,z'_1,z'_2$. For sufficiency the positive semidefinite matrix gives an abstract realization. The residual targets $d'_t=d_t-h_t a$ have Gram $H-hh^\top$, and their paired inner products with $z'_t$ are $Q_{tt}$. They can be placed in the actual $a^\perp$ while increasing or preserving **both** paired inner products.

To see this, assume first that all four residual lengths are positive. Use angles of oriented vectors in $[0,\pi]$. Let $u$ be the target separation, $v$ the decoded separation, and $w_t$ the two paired angles in the abstract realization. By the spherical triangle inequality $|u-v|\le w_1+w_2$. Split $|u-v|=r_1+r_2$ with $0\le r_t\le w_t$. In a plane of $a^\perp$ containing the two decoded residuals, place them at angles $0,v$. A spare direction exists if they are collinear. With $\sigma=\operatorname{sign}(u-v)$ place the target residuals at $-\sigma r_1,v+\sigma r_2$ with their prescribed lengths. This preserves their Gram and gives the desired comparisons. If a residual length vanishes, that paired inner product is zero regardless of orientation. Align the remaining nonzero pair if present and complete the prescribed residual Gram in the plane. Adding back $h_t a$ produces targets with Gram $H$. An isometry on the span extends to an orthogonal $L$, and (1) gives the required encoder. This proof does not require the abstract matrix in (2) itself to have rank at most $k$.

To evaluate the frontier at $B_2=b$, minimize the first loss expression on each feasible piece. If there are strict signs, first maximize a common margin between zero and one on all strict inequalities with the second budget in force. A positive optimum is necessary and sufficient. The weak feasible set in $h,Q$ is compact because the fixed Gram diagonals bound all entries. Once strict feasibility is known, interpolation toward that witness proves the weak problem gives the correct infimum. Impose the optimal first bound as well and repeat the margin test to decide attainment. Interpolation gives a witness at any positive excess when required. Take the least infimum over nonempty branches, checking tied branches for attainment. For algebraic data these constant-dimensional tests can also be implemented exactly using principal minors and real algebraic comparisons. No precision guarantee for a floating-point semidefinite solver is assumed.

In width two enumerate the two components of $O(2)$ by a rotation angle. Then $h$ is linear in its cosine and sine. Intersect each projected piece with the circle parameter and use the arc calculation below. This avoids relaxing a one-dimensional residual space.

## Arbitrary planar weight books

For $k=2$ there is a second reduction which works without the common-line assumption. At fixed axes it needs only linear solves and comparisons for decision, with univariate quadratics sufficient for recovery. With free axes it reduces to univariate signs.

Choose an invertible two-column matrix $D$ with $d_t=D f_t$. For independent targets take the targets as columns and use coordinate vectors $f_t$. For proportional targets take one nonzero target and its quarter-turn as columns. The coefficients $f_t$ depend only on the signed source relation. For two zero targets take $D=I$ and $f_t=0$. Write $Y=X^{-1}D$. Use a scalar $s$ for $\det Y$ and branch over $\sigma=\pm1$ with $\sigma s>0$. The candidate weight comparisons against $W$ become
$$
 2\sigma\langle D\operatorname{adj}Y,W-U\rangle_F
 \le \sigma(\|W\|_F^2-\|U\|_F^2)s,
$$
since $X=D\operatorname{adj}Y/s$. The adjugate is linear in dimension two. The private tests apply directly to $Y f_t$. Use strict signs where required.

All restrictions on $Y,s$ are now linear except $s=\det Y$. Homogenize by writing $Y=T/w$, $s=u/w$, $w>0$, collecting $z=(T,u,w)$ in the unit box $[-1,1]^6$. Every finite solution can be scaled into this box. Conversely any solution in the box recovers the original data. We need one zero of
$$
 q(z)=\det T-u w
$$
in the resulting possibly partly open polytope $P$.

**A finite sign test.** Reject empty $P$ by linear feasibility. Its closure $C$ is obtained by weakening the strict tests, and is compact. Write $C=\{z:Bz\le c\}$. For every independent subset $I$ of at most six rows, including the empty subset, use the linear equations
$$
 B_I z=c_I,\qquad \nabla q(z)=B_I^\top\lambda . \tag{3}
$$
The value of $q$ is constant on each nonempty affine solution set. Indeed the difference of the values at two solutions is the dot product of their displacement with the average gradient, which vanishes. Test by linear feasibility whether the solutions meet $C$ and whether they meet $P$.

Accept if a solution set meeting $P$ has value zero, or if the values for sets meeting $C$ include both a strictly positive and a strictly negative value. These are exact alternatives. Both global extrema on $C$ occur among the values found, since at an extremum the gradient vanishes along the tangent space of its minimal face. Choose a basis of active rows to get (3). A zero in $P$ with no sign change on $C$ is itself such an extremum. If both signs occur on $C$, interpolate each witness slightly toward a point in $P$ to retain the sign and enter $P$. A segment between the resulting points gives a zero in $P$ by a scalar quadratic. For the interpolation step a sufficiently small positive parameter can be found by halving until the sign is preserved. Recover $X$ from $D,Y$. This argument keeps zeros confined to forbidden faces from being mistaken for admissible witnesses.

**Free rotations.** For each reflection and sign choice parameterize the remaining angle by $r=\tan(\theta/2)$ and check $\theta=\pi$ separately. The entries of $D$ have denominator $1+r^2$ and numerators of degree at most two. After clearing the positive denominator the linear systems have univariate polynomial coefficients. Only signs of univariate polynomials are needed. In (3) take rank minors, solve any consistent system by a nonzero pivot minor with free variables zero, and record the sign of its rational $q$ value. Linear feasibility with strict signs may be tested by elimination. Split on the signs of the eliminated coefficients, retain zero rows in that variable and compare each lower bound with each upper bound, strictly if either side is strict. Clear denominators with known signs. This has bounded depth, since there are at most twelve real variables including multipliers. Collecting all possible pairwise eliminations and coefficient signs at each step gives polynomials of bounded degree. Their count is polynomial in the number of input comparisons, with potentially large fixed exponents. This is a count of arithmetic predicates. Exact root isolation and coefficient bit sizes are separate costs.

For rational or algebraic inputs, isolate these roots, test each root and one point per intervening interval. This yields the attainable orientations as arcs with individual endpoint flags and isolated points. At each candidate the two losses are affine in $\cos\theta,\sin\theta$. Intersect the attainable arcs with $D_2\le b$. For a nonconstant first loss take its minimum on the closure of each nonempty resulting arc using endpoints and contained stationary angles, then check whether any minimizing angle belongs to the actual feasible set. A constant first loss needs any feasible angle. This gives the exact infimum, attainment decision and witnesses or arbitrarily close witnesses at every budget, with $+\infty$ for an empty union.

The calculations here use the charged fields or free axes of the [main note](nearest-rounding.md#what-is-charged-and-what-is-rounded). They give structural alternatives to the [general algebraic formulation](gauge-frontier.md) in the stated deterministic cases. They do not assert a compact closed frontier for an unbounded basis, a practical running time for face enumeration, or a solution for every matrix book in higher width.
