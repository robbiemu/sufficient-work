# Two unrestricted planes and a row bound in every rank

Provisional investigation for [(P)](../../plans/weighted-planes.md). Independent check pending. The arguments establish the following parts of the proposed support inequality.

* With **two reducing planes**, (P) holds at arbitrary angles and positive scales. This gives the exact conditional randomized frontier in the stated model.
* With **any number of reducing planes**, the stronger row inequality holds at prices satisfying $\max(a_i,b_i)\ge(1+\sin\alpha_i)\min(a_i,b_i)$ on each plane. The direction of the inequality between scales may differ across planes.
* At other prices a relaxation using only the projected rows on each plane gives an explicit lower bound, always at least $2(\sqrt2-1)$ times the target. The relaxation has an exact solution. Its gap below (P) does not give a feasible counterexample.
* A rank constraint lost by the relaxation proves the row inequality for any number of equal ordinary angles with a common minimum amplitude across planes.

Take the task matrices $M,T$ from the plan. All private orthonormal frames and all common left axes are allowed. Write
$$
 e(X)=\|X\|_{1,e}-\|X\|_*,\qquad
 r(X)=\sum_j\|X_{j,:}\|_2-\|X\|_*,\qquad
 D(S)=\sum_j\sqrt{(P_S)_{jj}}-\dim S.
$$
Then $e\ge r\ge0$, and $D(S)$ is the row excess of an orthonormal frame of $S$. Put $\ell=\pi/4$, $f(t)=\cos t+\sin t-1$ on $[0,\ell]$, $I=f^{-1}$ and $d=f(\ell)$. The fold of $\alpha\in[0,\pi/2]$ is $p=\min(\alpha,\pi/2-\alpha)$. Write $w=f(p)$ and $F(S,T')$ for the sum of $f$ on the folded principal angles of two subspaces.

## The threshold argument in rank two

For a subspace of dimension at most two set
$$
 C(0)=0,\quad C(\mathbb Ru)=f(\min(\ell,\arccos\|u\|_\infty))\quad (\|u\|_2=1),\quad C(S)=D(S)\quad(\dim S=2).
$$
For arbitrary such subspaces,
$$
                           C(S)+C(T')\ge F(S,T').                 \tag{1}
$$

Here are the ingredients. For any coordinate subspace $Q$, $D(S)\ge F(S,Q)$. Split an orthonormal frame of $S$ into the two row blocks selected by $Q,Q^\perp$. The row sums dominate the nuclear norms of the blocks. These norms sum to the cosines plus the sines of the ordinary principal angles with padding by right angles if needed. Also, if $D(S)\le d$, the [row lemma](../../reviews/principal-angles/row-geometry.md) gives a coordinate space of the same dimension with total ordinary angular distance at most $I(D(S))$. The [angle transport bound](../../reviews/principal-angles/review.md#perturbing-and-folding-the-angles) bounds the sum of the absolute changes of the ordered angles to a fixed space by that distance. Folding each paired angle can only reduce its absolute change.

If one space is a line, its charge already covers any single fold when capped at $d$. Otherwise move it to a nearest coordinate line. With two lines move both, unless one charge already suffices. The angle triangle inequality, the row block bound for the opposite two-space and subadditivity of $f$ give (1). Here $f(\min(x+y,\ell))\le f(x)+f(y)$ on $[0,\ell]^2$ by concavity. A zero space is immediate.

For two two-spaces write the two folds as $q\le p$. If $D(S)\le f(q)$, move $S$ to its coordinate space $Q$ with total angle at most $\delta=I(D(S))\le q$. Let $z_i$ be the nonnegative parts of the decreases in the two paired folds. Then $\sum z_i\le\delta$. By concavity, the saving on either fold is at most $f(q)-f(q-z_i)$. This expression is convex in $z_i$ and zero at zero, so the total saving is at most $f(q)-f(q-\delta)\le f(\delta)=D(S)$. Apply $D(T')\ge F(Q,T')$. The same argument applies after swapping the spaces.

In the remaining case a violation of (1) would put both row costs in $[f(q),f(p))$ with sum below $f(q)+f(p)$. Hence
$$
                       I(D(S))+I(D(T'))<q+p .
$$
Indeed increase the sum of the costs to $f(q)+f(p)$ while staying in that interval with its right endpoint included. Convexity of $I$ then puts a maximum at the endpoint pair. The row lemma now moves both spaces to coordinate spaces with total ordinary distance below $q+p$. The sum of folds has to drop from $q+p$ to zero, contradicting angle transport. This proves (1).

Let $S_X(t)$ be the left singular subspace of $X$ at singular values strictly above $t$. For rank at most two,
$$
                  e(X)\ge\int_0^\infty C(S_X(t))\,dt .             \tag{2}
$$
In rank two with singular values $A\ge a>0$ the right side is $aD(\operatorname{im}X)+(A-a)C(\mathbb Ru)$, with $u$ a top singular direction. This is precisely the [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate) and its [review](../../../tc-overnight/reviews/alignment/review.md). Rank one follows from $\|u\|_1\ge\|u\|_\infty+\sqrt{1-\|u\|_\infty^2}$ when the largest entry is at least $1/\sqrt2$, and $\|u\|_1\ge1/\|u\|_\infty$ otherwise.

Apply (1) under the two integrals in (2). In particular for reducing planes the nonzero folds at level $t$ are precisely those whose two scales both exceed $t$. Directions without their partner give only zero folds. Thus
$$
 e(M)+e(T)\ge\int_0^\infty F(S_M(t),S_T(t))\,dt
              =\sum_i\min(a_i,b_i)w_i.                              \tag{3}
$$
The integral inequality on the left holds for any two matrices of ranks at most two on a common output space. The equality on the right uses the reducing hypothesis.

For the [product-unbiased ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), integral outputs bound each excess distortion below by the corresponding $e$. Use the original positive amplitudes before pricing. From the point with second excess zero and first excess $\sum_i a_i w_i$, spend $b_i w_i$ on the second task to save $a_i w_i$ on the first, in decreasing order of $a_i/b_i$. Join neighboring vertices by straight segments and continue at zero first excess. Add the individual floors to convert back to losses. Indeed (3) at all nonnegative prices by continuity gives each segment's supporting line. The [plane endpoints](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) attain the vertices and a conditional mixture of adjacent endpoints uses one mode bit with supplied transforms. This leaves the hard deterministic interiors open.

**Example.** Use ordinary cosine and sine pairs $(4,3)/5,(5,12)/13$ with scales $a=(4/5,3/5),\ b=(3/4,1/2)$. The folds have costs $2/5,4/13$. At prices $(1,16/15)$, the second list becomes $(4/5,8/15)$. Both planes contribute up to level $8/15$. Between $8/15$ and $3/5$ a two-space meets a line, then two lines meet up to $4/5$. The exact excess vertices in second, first order are $(0,164/325),(2/13,8/25),(59/130,0)$. Neither an equal-fold nor an opposite-order assumption is needed.

**Limit of this proof.** For $X=\tfrac12\left(\begin{smallmatrix}3&1\\1&3\end{smallmatrix}\right)$ the singular values are $2,1$. Its leading line bisects the coordinate axes. The integral in (2) is $d$, whereas $r(X)=\sqrt{10}-3<d$ and $e(X)=1$. Scaling by $1/2$ makes it a contraction. Thus (2) cannot use row costs alone. This example says nothing against (3) for the pair.

## An independent relaxation on each plane

Work in arbitrary rank. For a single plane call the heavier task's unit line $u$, its scale $a$, and the opposite line and scale $v,b$, so $a\ge b$. Write $c=\cos\alpha$, $s=\sin\alpha$ with $0<\alpha<\pi/2$. Complementary or coincident endpoints with zero fold can be omitted. Project each coordinate axis into the plane and write its component as $\sqrt{t_j}z_j$, with $z_j$ unit when $t_j>0$. Then
$$
           \sum_j t_j z_jz_j^\top=I_2,\qquad
           X_j=u^\top z_j,\quad Y_j=v^\top z_j .
$$
For each row the weights $t_j$ across planes sum to at most one. Jensen's inequality for the square root, including any unused weight at zero, bounds the task row lengths from below by the sums of $t_j a|X_j|$ or $t_j b|Y_j|$ on their respective planes. Relax the coupling between planes and minimize each sum $\sum_j t_j(a|X_j|+b|Y_j|)$ under just the displayed identity. Denote its infimum by $L_*$. Consequently $r(M)+r(T)\ge\sum_i(L_{*i}-a_i-b_i)$.

**Separated scales.** If $a\ge b(1+s)$, for a unit $z$ with projections $X,Y$ one has
$$
 a|X|+b|Y|-aX^2-bXY-bs(1-X^2)
 \ge (1-|X|)\big[(a-bs)|X|+b|Y|-bs\big]\ge0 .                     \tag{4}
$$
Indeed the determinant of the two lines gives $s\le |X|+|Y|$. Summing yields $L_*\ge a+b(c+s)$, attained by the two orthonormal directions $u,u^\perp$. This proves the row version of (P) under the stated price test on every plane.

**Exact relaxed price.** For all ratios the answer is the minimum on $[0,\alpha]$ of
$$
 L(\theta)=a\frac{c+\sin\theta}{\cos(\alpha-\theta)}
          +b\frac{c+\sin(\alpha-\theta)}{\cos\theta} .
$$
For any such $\theta$, set $x=\cos\theta$, $y=\cos(\alpha-\theta)$ and take the direction at $\theta$ from $u$ towards $v$, followed by $u^\perp,v^\perp$. The respective weights
$$
          c/(xy),\qquad \sin(\alpha-\theta)/(sx),\qquad \sin\theta/(sy)
$$
give the identity, as seen by testing on $(u,u),(u,v),(v,v)$. Their cost is $L(\theta)$. On the larger interval $(\alpha-\pi/2,\pi/2)$ the derivative
$$
 L'(\theta)=c\left[\frac a{1+\sin(\alpha-\theta)}
                   -\frac b{1+\sin\theta}\right]
$$
is strictly increasing. In the separated case the minimum on $[0,\alpha]$ occurs at zero and (4) applies. Otherwise the unique minimizer $\theta_*$ lies in $(0,\alpha/2]$, also minimizing on the larger interval.

For this interior case put $L=L(\theta_*)\ge a+b$, the last inequality following from $|X|\ge X^2$, $|Y|\ge Y^2$ in the attaining measure. A quadratic lower bound is
$$
 Q(X,Y)=\frac{aX^2+bY^2}{s}
          +\left(L-\frac{a+b}{s}\right)\frac{XY}{c}\le a|X|+b|Y|.
$$
For $XY>0$, sign $z$ to give positive $X,Y$. With $\theta$ in the larger interval the difference, multiplied by $c/(XY)$, is $L(\theta)-L$. For $XY\le0$, use $L\ge a+b$ and $(1-s)/c\le c$. Then
$$
 s Q\le a|X|(|X|+c|Y|)+b|Y|(|Y|+c|X|)\le s(a|X|+b|Y|)
$$
by $X^2+Y^2-2cXY=s^2$. Summing the quadratic test proves $L_*=L$. Consequently the threshold $1+s$ in (4) is sharp for this relaxation.

At $a=b$ the bisector minimizes and elementary simplification gives
$$
        L_*-2b=bw\,\frac{2}{1+\cos(\alpha/2)+\sin(\alpha/2)} .
$$
Increasing the heavier amplitude by $\Delta$ increases the relaxed cost by at least $\Delta$, since $\sum_j t_j |X_j|\ge1$. This gives the claimed factor $2/(1+\sqrt2)$ in every rank. The factor is approached in the relaxation as $\alpha\uparrow\pi/2$ with equal amplitudes.

**Why the relaxation can lose.** With $a=b=1$, $(c,s)=(7,24)/25$, the two perpendicular lines receive weight $25/32$ each, and the bisector receives $7/16$. The cost is $11/5$, below the orthogonal price $56/25$. In fact if any plane has an interior minimizer, simultaneous equality in the relaxed row bound is impossible for the active planes with positive ordinary angles.

To see this, equality in the quadratic test requires each direction to be $u^\perp$, $v^\perp$ or the interior minimizing line. The opposite-sign comparison is strict for $XY<0$ and the positive-sign minimizer is unique. The interior line has weight $c/(xy)<1$ because $xy-c=\sin\theta_*\sin(\alpha-\theta_*)>0$. Thus more than unit mass lies on the two perpendicular lines. A separated plane has exactly unit mass there. Indeed equality in (4) allows only $u,u^\perp$ and possibly $v^\perp$ at the threshold, and the off-diagonal of the frame identity in the $u,u^\perp$ basis excludes positive mass at $v^\perp$.

Equality in Jensen requires each row with any plane component to lie entirely in the joint span, since some task has nonzero length there. A perpendicular component then forces the whole row to vanish on its corresponding task. For $h$ planes this would require more than $h$ coordinate axes in the joint span vanishing on one task or the other. In the respective perpendicular frames their two coefficient spaces are orthogonal under the invertible pairing $\operatorname{diag}(c_i)$. Their dimensions sum to at most $h$, a contradiction. This argument concerns equality in the relaxed bound. The size of the gap to the true row optimum remains open in general.

## Restoring a rank constraint for a common angle

Suppose $U^\top V=cI_h$ and all plane minima equal $m$. For any row of $U$ write $x$ for its length. Its contribution to the row sum of $M$ is at least $\sum_i a_i U_{ji}^2/x$ by root mean square, with value zero at $x=0$. Subtracting $\sum_i a_i U_{ji}^2$ leaves at least $m(x-x^2)$. Thus it suffices to prove the flat row bound.

Work first in the joint span. Write $y$ for the corresponding row length of $V$. Then $x,y\le1$ and $x+y\ge s$, the latter by applying the determinant estimate from (4) on every plane and the Euclidean triangle inequality. We have
$$
       (1+c+s)(x+y-s)\ge x^2+y^2-s^2+2\min(c,xy).                  \tag{5}
$$
For $xy\le c$ this uses $s\le x+y\le1+xy\le1+c$. For $xy\ge c$ the difference is concave in each variable separately. Fixing $x\in[c,1]$ reduces the check to $y=c/x$ or $y=1$. The second edge reduces to its endpoints, and the difference at $(1,1)$ is $s(1-c)\ge0$.

For row vectors $U_j,V_j$ we have $cI_h=\sum_j U_j^\top V_j$, so
$$
                              \sum_j\min(c,x_j y_j)\ge hc.           \tag{6}
$$
Indeed discard the $k$ terms of norm above $c$ by projecting off the span of their left vectors. The remaining nuclear norms cover at least $(h-k)c$. This also works when $k\ge h$ by using the discarded terms alone.

For extra ambient rows let $t$ be each axis's squared projection onto the joint span. Apply (5) to normalized lengths $x/\sqrt t,y/\sqrt t$ and multiply by $t$. The left side with $x+y$ in place of $\sqrt t(x+y)$ only increases. To retain the cap $c$ in (6), apply (5) directly whenever $xy\ge c$, using $s t$ on the left and $s^2 t$ on the right in place of $s,s^2$. When $xy\le c$ the required inequality becomes
$$
                   (x+y)(1+c+s-x-y)\ge s(1+c)t .
$$
It follows from $s\sqrt t\le x+y\le1+c$ by concavity and checking the endpoints. Summing with $\sum t=2h$, $\sum x^2=\sum y^2=h$ and (6) proves $\sum_j(x_j+y_j)\ge h(1+c+s)$. This gives the announced row bound for identical ordinary angles.

One follow-up is whether a version of (6) that weighs distinct principal cosines and amplitudes can recover the full row support inequality. A separate question is how far (2) extends to higher ranks with the entrywise cost.

## Checks

The [exact replay](check.py) checks the two-plane prices and a shared-uniform realization of the vertices, the single-matrix boundary, the three-line measure and a three-plane separated example. It uses Python 3.11 and no randomness. These are checks of the examples. The proofs above are analytic. Run from the repository root.

```sh
set -e -o pipefail
p=artifacts/tc-followup/axes/row-cost
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
```
