# What do the saved dots decide about an update?

For a repeated selection request, suppose a service has already paid for all candidate lengths, all candidate dots against a small query bank and the bank Gram. The score of each row against any combination of the bank is known. Two proposed winner sets are therefore available. The service has discarded the pairwise dots between candidates. **Can it still certify that the two centered updates have cosine at least $\rho$?**

Here is a sharp test in one positive scalar. It includes an attaining adverse completion. It applies to exact observations. The [interval screening rule](../span/README.md) handles an error allowance with a sufficient bound. Setup for either test is a separate expense. In particular, neither procedure saves the first acquisition of full scores.

## Statement and observations

Let $N>k>0$ and $0<\rho<1$. Fix two $k$-sets $S,F$ and a known orthogonal projection of every candidate. Write a row as $(h_i,b_i)$ with $h_i$ visible and
$\ell_i\le\|b_i\|\le r_i$, with finite nonnegative ordered bounds. Allow **every joint choice** in the common unseen space subject only to those bounds. For the exact saved dots, take the visible space to be the span of the queries. Given their Gram $H$, row dot columns $d_i$ and squared norms $n_i$, check $H\succeq0$, $d_i\in\operatorname{im}H$ and $e_i^2=n_i-d_i^\top H^+d_i\ge0$. Set $\ell_i=r_i=e_i$. Visible pairwise dots are $d_i^\top H^+d_j$. The checks are necessary and sufficient if there is room for the residuals. An additional known orthogonal block can be included in the visible space by projecting the remaining dots after subtracting that block's contributions. Reject inconsistent observations.

The means on $S,F$ after subtracting the population mean have visible parts $p,r$. Put $a=1/k-1/N$, $b=1/N$. Then the two full means are
$$
 x=(p,u+a v-b w),\qquad y=(r,u-b v+a w),
$$
where $v,w$ are sums over $S\setminus F,F\setminus S$, respectively, and $u$ is the sum with coefficients $a$ on common winners and $-b$ outside the union. This is the three-group reduction of [the normalized-direction test](../../tc-overnight/t/theory/normalized-direction.md#a-necessary-and-sufficient-check-with-small-matrix-blocks). The sets are **fixed**, so no further constraints from selection couple the lengths.

For any coefficient list $c_i$ the possible lengths of its residual sum in a plane form precisely
$$
 \mathcal I(c)=[\max(0,\max_i(|c_i|\ell_i-\sum_{j\ne i}|c_j|r_j)),\ \sum_i|c_i|r_i].
$$
Use $[0,0]$ for an empty list. Indeed, adding one interval $[m,M]$ to $[l,h]$ by vector addition gives all lengths from $\max(0,l-M,m-h)$ to $h+M$, by the triangle inequalities and continuity. This proves the formula by induction and constructs the segments backwards in any chosen plane.

First check each update for possible zero. This is exactly a zero visible part with zero in its full coefficient interval. If possible, defined directions are not guaranteed. Otherwise set
$$
 [L,U]=\mathcal I(u),\qquad V=\max\mathcal I(v),\qquad W=\max\mathcal I(w)
$$
using the indicated coefficients. Only these four numbers and $\|p\|^2,\|r\|^2,p^\top r$ are needed after the zero checks.

## The scalar calculation

For each $\lambda>0$ put
$$
 \alpha=1-\rho\lambda,\quad \beta=1-\rho/\lambda,\quad A=\alpha+\beta,
 \quad B=a\alpha-b\beta,\quad C=a\beta-b\alpha,
$$
$$
 D=a^2+b^2+\rho ab(\lambda+1/\lambda),\quad
 E=-2ab-\rho(a^2\lambda+b^2/\lambda),\quad
 G=-2ab-\rho(b^2\lambda+a^2/\lambda).
$$
Thus $D>0$, $E,G<0$, and $AD-BC=(a+b)^2(1-\rho^2)>0$. Compute the following.

1. Let $s=U$ if $A\le0$. Otherwise clip $|BV-CW|/A$ to $[L,U]$.
2. Start with $t=-1$. If $BC>0$ and $VW>0$, instead clip
$$
 t=\frac{(sBC/D)^2-B^2V^2-C^2W^2}{2BCVW}
$$
to $[-1,1]$. Put $z=\sqrt{B^2V^2+C^2W^2+2BCVW t}$.
3. Use the scalar value
$$
 m(\lambda)=
 2p^\top r-\rho(\lambda\|p\|^2+\|r\|^2/\lambda)
 +EV^2+GW^2+A s^2+2DVW t-2s z . \tag{1}
$$

**Theorem.** After the nonzero checks the exact worst margin
$\min (2x^\top y-2\rho\|x\|\|y\|)$ equals $\max_{\lambda>0}m(\lambda)$ in any residual dimension at least two. A nonnegative maximum assures the desired cosine, including equality. A negative one permits a completion violating it. In smaller dimensions a pass is sufficient. Applying the test to continuously varying norm intervals requires the two sets to stay fixed, or to be certified separately for the regions under consideration.

### Proof that (1) is the inner minimum

First minimize the linearized margin $2x^\top y-\rho(\lambda\|x\|^2+\|y\|^2/\lambda)$. In the unseen part the coefficients of $\|v\|^2,\|w\|^2$ are $E,G<0$. The minimum uses lengths $V,W$. For example any point strictly inside the $V$-ball is a convex combination of two points on its sphere, which are allowed by the interval. Strict concavity in $v$ rules out an interior minimum. The other groups can be held fixed.

For those lengths let $t$ be the cosine between $v,w$, arbitrary if one is zero. Orient $u$ of length $s$ against $Bv+Cw$, with any orientation when that vector vanishes. This leaves exactly
$$
 A s^2+2DVWt-2s\sqrt{B^2V^2+C^2W^2+2BCVWt}. \tag{2}
$$
When $BC\le0$ the smallest $t$ minimizes this expression. With $VW=0$ the angle drops out. Minimizing the resulting quadratic on $[L,U]$ gives step 1, since its linear term is nonpositive.

Otherwise $BCVW>0$, which forces $A>0$. At fixed $s$ use $z$ as the variable on $[|BV-CW|,|B|V+|C|W]$. The quadratic in $z$ has its minimum at the projection of $sBC/D$ onto this interval, giving step 2. For $z$ pinned to the lower endpoint $z_0$ the minimizing $s$ is $z_0/A$, inside that first region by $AD>BC$. With interior $z$ the objective increases with $s\ge0$ since its quadratic coefficient is $A-BC/D>0$ and there is no linear term. Beyond that region, with $z$ pinned to its upper endpoint $z_1$, $s\ge Dz_1/(BC)>z_1/A$, so the objective increases there too. This proves step 1 with both clips, including $L>0$.

### Why maximizing gives a matching lower bound and an adversary

First allow three unseen dimensions. The feasible Grams of $(u,v,w)$ are exactly the positive semidefinite matrices with diagonals in the three squared intervals. This is compact and convex. Write $X=\|x\|^2,Y=\|y\|^2,Z=x^\top y$. All three are affine functions of this Gram and $X,Y$ are bounded away from zero after the initial checks. At a minimizer of the smooth convex function $2Z-2\rho\sqrt{XY}$, its first-order condition says that the same Gram minimizes the linearized expression at $\lambda_*=\sqrt{Y/X}$. Indeed the gradients agree there. The two values also agree, and each linearized expression is everywhere at most the true margin by AM–GM. This proves equality with the maximum.

To recover a witness at any maximizing scalar, choose a minimizing Gram satisfying $Y=\lambda_*^2 X$. Such a Gram exists. For instance, evaluating the linearized expression at any true minimizing Gram sandwiches it between the equal extrema, so equality in AM–GM holds. One can solve these constant-size linear and Gram constraints at the exact value. A direct alternative is to recover a minimizing triple in steps 1 and 2 and impose the ratio on any free orientations or tied lengths. A generic inner minimizer at a kink does **not** by itself certify an adverse completion.

To work in a plane, keep lengths and both $u^\top v,u^\top w$ fixed and align the components of $v,w$ perpendicular to $u$ oppositely. If $u=0$, take the two vectors antiparallel. This can only decrease $v^\top w$, which increases $X,Y$ weakly and decreases $Z$ weakly. The original minimum thus persists, as in the [earlier planar argument](../../tc-overnight/t/theory/normalized-direction.md#a-necessary-and-sufficient-check-with-small-matrix-blocks). Use the interval constructions to recover the individual rows. This supplies a completion attaining the minimum.

## Computation and a common simplification

The scalar function is concave as the infimum of concave functions and tends to $-\infty$ at either end. With algebraic data one can use exact sign tests. Each clipping transition, absolute value and exceptional zero is a polynomial sign condition after clearing positive denominators and branching on signs. At an endpoint $z=|BV\pm CW|$ and in the interior $z=sBC/D$. On each piece (1) is thus rational in $\lambda$ of absolutely bounded degree. Test endpoints and derivative roots, with one sample per constant piece. This uses a bounded number of real algebraic operations after the seven aggregate values. Arithmetic in sums of many radicals may be costly in bit operations. Computing the projections and intervals takes $O(d^3+Nd^2)$ arithmetic for $d$ bank directions and $O(Nd)$ per pair after projection, plus any extra visible-block Gram evaluation. Storage, building the dots and verifying their accuracy remain charged.

If $L=0$ one can always take the switching sums antiparallel. For $BC>0$ this follows from $s\le|BV-CW|/A$ and $AD>BC$. For $A>0$ when also $U\ge|BV-CW|/A$, (1) simplifies to
$$
 m(\lambda)=2p^\top r-\rho(\lambda\|p\|^2+\|r\|^2/\lambda)
 -\frac{1-\rho^2}{A}\frac{(V+W)^2}{k^2}.
$$
This identifies exactly when the earlier unbounded-center relaxation loses nothing at a given scalar. With $L=0$ a single rational trial $\lambda$ and outward arithmetic can certify a pass. Conversely any realized configuration of the segment lengths and angles showing a strict failure certifies insufficient information without root isolation. Cases where neither test settles the sign must remain open.

## Two checks on the assumptions

* Take two selected singletons and two unselected rows, with visible scalar values $3,3,-3,-3$ and residual lengths $1,1,0,0$. With $k=1$ the switched residuals can be opposite, the midpoint vanishes and the cosine is $8/10$. This is the worst value. At $\lambda=1$ the linearized margin vanishes for $\rho=4/5$, proving equality. If the visible 3s are replaced in magnitude by $299/100$ the same completion violates the target. No tie-breaking rule on the saved scores can supply the missing angle.
* The [four-row example](../../tc-overnight/t/theory/normalized-direction.md#why-one-dimension-can-be-insufficient) has $L=U>0$. It shows why an adversary restricted to signed scalar residuals can miss failures. A prior that couples different candidates or fixes anchor means can also shrink the completion set. In those models failure of this unrestricted test only proves the need for additional information.
