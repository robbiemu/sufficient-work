# One coordinate space for both images up to thirty degrees

Proposed extension of the [small-angle proof](../../axes/flat-rows/small-angles/README.md). Independent review pending. The [review of the original claim](review.md) stands separately.

Let $S,T$ be real subspaces of a finite-dimensional Euclidean space, of ranks $p\le q$. In any orthonormal coordinates write
$$
D(S)=\sum_j\|P_S e_j\|-p,\qquad F(S,T)=\sum_{i=1}^p f(\theta_i),\qquad
f(u)=\cos u+\sin u-1
$$
for the ordinary principal angles $\theta_i$. **If every paired angle lies in $[0,\pi/6]\cup\{\pi/2\}$, then $D(S)+D(T)\ge F(S,T)$.** This permits extra directions on either side.

## Moving both spaces to one coordinate space

Take $a=\pi/6$, $s=\sin a=1/2$, $c=\cos a=\sqrt3/2$, $b=f(a)$ and $g(u)=f(\min(u,a))$. Let $j_0$ count the paired right angles. The sum of $g$ on the original angles is $F(S,T)+j_0 b$.

For any coordinate space $H$ of dimension $k$, write $G(U,H)$ for the sum of $g$ over the paired angles of $U,H$. Then
$$
 F(S,T)+j_0 b\le G(S,H)+G(T,H)
             +b\big[(p-k)_++(k-q)_+\big].                       \tag{1}
$$
Indeed rotate each space toward $H$ along all its paired principal planes. Each space ends inside $H$ or containing $H$, according to rank. If $k\le p$ the images then share $H$. If $p\le k\le q$ the smaller lies in the larger. If $q\le k$ their intersection has dimension at least $p+q-k$. These facts give the last term of (1).

One principal rotation of size $\delta$ changes the sum of $g$ by at most $g(\delta)$. The angles before and after interlace those of the fixed hyperplane by compression, with padding by right angles when the moving frame is larger. The change intervals therefore have disjoint interiors and their total length is at most $\delta$ by [angular transport](../principal-angles/review.md#perturbing-and-folding-the-angles). Integrate the nonnegative decreasing derivative of $g$ on them. The padding contributes a constant throughout.

## Two secants with equal rank costs

Put
$$
 \tau=2-\sqrt3,\qquad r=\tau c,\qquad R=r+c-s,\qquad
 d=c+r=s+R=(1-\tau)(1+s).
$$
Thus $0<r<s<R<c<1$ and $cr=(1-s)(1-R)=bd/2$. Use $J(z)=\sqrt{1-z}-(1-z)$ and $K(z)=\sqrt z-z$ up to $z=s^2$. After that continue each by its secant to $1-r^2$ for $J$ or $R^2$ for $K$, extending to $1$. Denote these concave functions by $\bar J,\bar K$. Their terminal slopes $1-1/d,1/d-1$ cancel, so
$$
 \bar J(1)=\bar K(1)=b/2,\qquad
 \bar J(\sin^2 u)+\bar K(\sin^2 u)=g(u).
$$

For a space $U$ of rank $m$ and $z_i=\|P_U e_i\|^2$, sum $\bar J(1-z_i)$ on selected axes in $H$ and $\bar K(z_i)$ on the others. Denote the result by $B(U,H)$. Applying concavity to the diagonals of the two compressed projectors gives
$$
 B(U,H)\ge G(U,H)+|m-k|b/2.                                    \tag{2}
$$
The selected block of $I-P_U$ has eigenvalues $\sin^2\delta_i$ for paired angles $\delta_i$ and $(k-m)_+$ additional ones. The other block of $P_U$ has the same positive paired values and $(m-k)_+$ additional ones, up to zeros. This follows by splitting a frame for $U$ into two row sets.

Write $S_0=S\cap T^\perp$, $T_0=T\cap S^\perp$, of dimensions $j_0,q-p+j_0$. We will choose $H$ so that
$$
 B(S,H)+B(T,H)\le D(S)+D(T)+\tfrac b2(\dim S_0+\dim T_0).         \tag{3}
$$
This suffices. Indeed $(|p-k|+|q-k|)/2=(p-k)_++(k-q)_++(q-p)/2$. Inserting (2) in (3) and then using (1) cancels all rank terms.

## Choosing an axis

For one axis $e$, order the two projection lengths as $x\le y$, naming the corresponding spaces $U,V$. Let $V_0=V\cap U^\perp$ and $V_1=V\ominus V_0$. We have
$$
 \|P_{V_0}e\|^2\ge y^2-\frac{(x+s\sqrt{1-y^2})^2}{c^2}.           \tag{4}
$$
Indeed the projection onto $U_1=U\ominus(U\cap V^\perp)$ has least stretch at least $c$ on $V_1$, vanishes on $V_0$ and has norm at most $s$ on $V^\perp$. Apply it to $P_V e=e-P_{V^\perp}e$. The inequality also holds when $V_1$ is zero.

For a length $u$, the amount added by the selected secant to $u-u^2$, multiplied by $d$, is $(r-u)(c-u)$ for $u\le c$ and zero otherwise. The unselected amount on the same scale is $(u-s)(u-R)$ for $u\ge s$ and zero otherwise. Leave the axis out if $y\le R$. Include it if $y>R$ and $x\ge r$. In both cases the joint addition is nonpositive.

It remains to handle $x<r$ and $y>R$. Put $w=\sqrt{1-y^2}$. The two possible joint additions on the scale $d$ are
$$
 A=(r-x)(c-x)-(y-r)(c-y)_+,\qquad B=(y-s)(y-R),
$$
for inclusion and exclusion respectively. By (4) it suffices to show
$$
 \min(A,B)\le C=cr y^2-\tau(x+s w)^2\le cr\|P_{V_0}e\|^2.          \tag{5}
$$
Summing gives (3), since $cr/d=b/2$ and the squared projections onto the chosen orthogonal-only parts sum to at most $\dim S_0+\dim T_0$.

At fixed $y$, $C-B$ decreases with $x$ and $C-A$ increases. The latter derivative is at least $d-2(1+\tau)r-2\tau s>0$. Thus it suffices to find $x_*$ with $0\le x_*\le r$ and $A\le B\le C$ there. Exclude for $x\le x_*$ and include otherwise. Expanding gives
$$
 C-B=(1-\tau)(1-y)(y-s)-\tau x^2-2\tau s xw.                   \tag{6}
$$

* For $R\le y\le c$ use $x_*=11/100$. Here $A-B$ is independent of $y$ because $c+r=s+R$. At $y=R$ it is $(r-x_*)(c-x_*)-(R-r)(c-R)<0$. The concave quadratic $(1-y)(y-s)$ is smaller at $R$ than at $c$, and $w$ is largest at $R$. Hence (6) is smallest at $R$. There $B=0$ and $C>0$ since $cR-s\sqrt{1-R^2}>11/100$. All strict comparisons follow from $0.866<c<0.867$, which gives $0.232<r<0.234$ and $0.598<R<0.601$.
* For $c\le y\le1$ use $x_*=1-y\le1-c<r$. Here $A-B=2(1-d)(1-y)\le0$. At this $x_*$ the right side of (6) is $(1-y)[y-s-\tau(1-s)-2\tau s w]$. The bracket is at least $c-s-\tau>0$ since $w\le s=1/2$.

This proves (5) including the boundary $y=1$ and completes the argument.

## Consequence and a boundary

Apply the [leading-line estimate](../../axes/polar-support/README.md#consequence-for-the-two-products) with its [reviewed hypotheses](../leading-charge/review.md). In the [weighted support problem](../../plans/weighted-planes.md) suppose each positive spectrum is constant except for at most one larger value. The paired reducing planes may now have any angles in $(0,\pi/6]$. A commuting remainder may be present if the same spectral condition holds across each whole product. The two full images satisfy the bound above. At all higher thresholds a line or an empty space appears on at least one side, so the reviewed line comparison applies. Each active pair contributes its angle cost until the smaller priced scale, while simultaneous eigenvectors on the remainder contribute zero. This yields (P) and the conditional polygon under the [stated ternary assumptions](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula).

For example take the three cosine-sine pairs $(15,8)/17,(12,5)/13,(24,7)/25$ and positive scales $(1,1/2,1/2)$ and $(1/2,3/4,1/2)$. At second price $4/3$ the support is $4/17+2/13+3/25$. The first pair lies outside the original cutoff.

The row test has a limit. Replace $c,s$ by $45/53,28/53$ and set $\tau=s/(1+c)$, retaining $r=\tau c$ and $R=r+c-s$. For unit lines $(x,\sqrt{1-x^2})$ and $(y,\sqrt{1-y^2})$ with $x=3/40$, $y=29/50$, the angle has cosine greater than $c$. Yet both $A,B$ are strictly positive on the first axis and there are no orthogonal-only parts. This defeats the per-axis test at those parameters. Whether summing the slack across axes can extend the interval remains open here. The [rational checks](check.py) include this example.
