# Two equal ordinary angles with the larger scales on the same plane

This settles the price at the separating budget in [the equal-fold example](weighted-equality.md). With the same two images and the same singular lists, at task 2 excess $1/5$ the first task needs excess **$2/5$ in the same order and $1/5$ in opposite order**. Both values hold even with conditional randomization.

More generally the argument gives all randomized budgets for proportional pairs of scales in the same order, and the outer deterministic intervals when the scale ratio is at least two. The key single-task estimate separates the cost of the two-dimensional image from the cost of its first singular direction.

## Model and result

Use the [weighted plane model](weighted-planes.md). Two products $C_t=AB_t$ of operator norm at most one share deterministic orthogonal left axes, an invertible inner map and one ternary weight decode. Each has private orthogonal right axes. Round the in-range factors adjacently and with the specified means on $\{-1,0,1\}$. Require unbiased products in the transformed coordinates. The real transforms are supplied free. Loss $D_t$ is the expected squared Frobenius product error, and $e_t=D_t-\|C_t\|_*+\|C_t\|_F^2$ is the excess above its separate floor. Conditional randomization imposes the same assumptions in each mode.

Both products have rank two. Suppose that in two mutually orthogonal principal planes the singular scales of task $t$ are $s_t(a,1)$ in that order, $a\ge1$. Write $S,T$ for the two images. Assume both ordinary principal angles equal $\alpha\in(0,\pi/2)$, with the singular lines corresponding on each plane. Set
$$
 \ell=\pi/4,\qquad p=\min(\alpha,\pi/2-\alpha),\qquad
 f(x)=\cos x+\sin x-1\ \ (0\le x\le\ell),\qquad
 I=f^{-1},\qquad d=f(\ell),\qquad w=f(p).
$$
Write $E_t=e_t/s_t$ and constrain $E_2\le B$. Negative $B$ is infeasible. At $B\ge(a+1)w$ the deterministic minimum of $E_1$ is zero.

**Randomized axes.** The minimum at every feasible budget is
$$
 \max(0,(a+1)w-B).
$$
One bit selecting between the endpoint configurations suffices with the two sets of transforms supplied.

**Deterministic axes.** When $a\ge2$, the minimum on the outer intervals is
$$
 \begin{cases}
 a w+f(p-I(B)),&0\le B\le w,\\
 f(p-I(B-aw)),&aw\le B\le (a+1)w.
 \end{cases} \tag{1}
$$
The two cases meet the randomized lower bound at $B=0,w,aw,(a+1)w$. Both follow by first splitting the smaller-scale plane with the other plane fixed at the appropriate endpoint. The inner interval $w<B<aw$ remains open here. Equal scales $a=1$ are already covered at every budget by Case A of the weighted note.

## A rank-two estimate

Let $M$ be a real matrix of singular values $a,1$ with orthonormal left directions $u,v$ in that order and arbitrary ambient sizes. Define
$$
 r_j=\sqrt{u_j^2+v_j^2},\qquad
 D(S)=\sum_j r_j-2 \quad (S=\operatorname{span}(u,v)),\qquad
 \eta(u)=\min(\ell,\arccos\|u\|_\infty).
$$
The row lengths $r_j$ depend only on $S$. We claim
$$
 \boxed{\|M\|_{1,e}-(a+1)\ \ge\ D(S)+(a-1)f(\eta(u))}. \tag{2}
$$
For $a=1$ use the Euclidean row lengths. For $a>1$ first compress the right plane to two coordinates without increasing any row's entrywise norm, by the [plane compression lemma](nuclear-axes.md) and [its review](../../reviews/axes/review.md). Thus it suffices to treat columns
$$
 x=a c u+s v,\qquad y=a s u-c v,\qquad c\ge s\ge0,\qquad c^2+s^2=1.
$$
Column signs, column order and the sign of $v$ permit this form.

Put $X=\|x\|_2$, $Y=\|y\|_2$, $h=\langle x,y\rangle=(a^2-1)cs$, $m=XY$ and $z=(m+h)/a$. Then $m^2=a^2+h^2$, $1\le z\le a$ by $h\le(a^2-1)/2$. In each row
$$
 (u_j,v_j)=x_j(c/a,s)+y_j(s/a,-c).
$$
The coefficient vectors have norms $Y/a,X/a$ and inner product $-h/a^2$. Put $l_j=(Y|x_j|+X|y_j|)/a\ge r_j$. When $x_j y_j>0$ we have
$$
 l_j^2-r_j^2=2(m+h)x_jy_j/a^2,\qquad
 l_j\le\sqrt{2/(1-h/m)}\,r_j=\sqrt{1+z^2}\,r_j .
$$
For the inequality, the squared norm of the sum is at least $1-h/m$ times the sum of the squared component lengths. Since $r_j\le1$ and the positive products sum to at least $h$, the total slack satisfies
$$
 \sum_j(l_j-r_j)\ge
 \frac{2(m+h)h}{a^2(1+\sqrt{1+z^2})}
 =\frac{z^2-1}{1+\sqrt{1+z^2}}\ge 2d(z-1). \tag{3}
$$
The last inequality uses $\sqrt{1+z^2}\le z+\sqrt2-1$ for $z\ge1$.

Use the support function
$$
 G(\xi)=\max_{\|w'\|_\infty\le1,\ \|w'\|_2\le\sqrt2}\langle w',\xi\rangle.
$$
It is subadditive and bounded by $\min(\|\xi\|_1,\sqrt2\|\xi\|_2)$. For unit $u$, $G(u)=1+f(\eta(u))$. Indeed $\sqrt2 u$ is feasible if $\|u\|_\infty\le1/\sqrt2$. Otherwise the maximum places a signed unit on the largest entry and uses the remaining unit of Euclidean norm in the tail direction. This follows from Cauchy on the tail and monotonicity of $t\|u\|_\infty+\sqrt{2-t^2}\sqrt{1-\|u\|_\infty^2}$ on $[0,1]$.

Subtracting $\sum r_j$ from the entrywise sum gives
$$
 \frac{a-Y}{a}\|x\|_1+\frac{a-X}{a}\|y\|_1+\sum_j(l_j-r_j).
$$
Use $a\ge X,Y$, $u=(cx+sy)/a$ and subadditivity of $G$. To pay $(a-1)G(u)$ it suffices for (3) to cover
$$
 R=\frac{\sqrt2}{a}\big[((a-1)c-a+Y)X+((a-1)s-a+X)Y\big]. \tag{4}
$$
Both coefficients are nonnegative. For example $Y^2-(a-(a-1)c)^2=2a(a-1)c(1-c)$.

For completeness put $K=(z-1)^2/z$. Direct expansion using $m-h=a/z$ gives
$$
 X+Y=\sqrt{(a+1)^2+a K},\qquad
 \frac{cX+sY}{a}=\sqrt{1+\frac{1-z^{-2}}{a^2-1}} .
$$
In (4) use $\sqrt{1+t}\le1+t/2$ on the second expression and rationalize the first to obtain
$$
 \frac R{\sqrt2}
 \le K\left(1-\frac a{a+1+X+Y}\right)
     +\frac{1-z^{-2}}{2(a+1)}
 \le K\left(1-\frac{dz}{z+1}\right)+\frac{z-1}{2z^2}.
$$
Here $X+Y\le\sqrt{2(a^2+1)}\le\sqrt2(a+1)$ and $a\ge z$. For $z>1$ the last expression divided by $z-1$ is at most $1-d$, since the difference is
$$
 \frac1z-\frac{2d}{z+1}-\frac1{2z^2}
 =\frac{(2-4d)z^2+z-1}{2z^2(z+1)}>0.
$$
At $z=1$ the bound is immediate. Hence $R\le 2d(z-1)$ and (2) follows.

## Two rank-two images with equal ordinary angles

Define $A_p(x)$ for $0\le x\le2p$ by $f(x)$ up to $p$ and $w+f(x-p)$ thereafter. We prove that for some $0\le z\le2p$,
$$
 D(S)\ge A_p(2p-z),\qquad D(T)\ge A_p(z). \tag{5}
$$
For any two angles capped at $p$, the sum of their $f$-costs dominates $A_p$ of their sum by concavity. For a coordinate subspace $Q$ let $J_p(T,Q)$ sum the folded angles capped at $p$. With $z=J_p(T,Q)$ the second bound in (5) always holds. Indeed the sum of Euclidean row norms of a frame of $T$ is at least the nuclear norm on the rows in $Q$ plus that on the other rows, by decomposing each block into individual rows. Subtracting two gives at least the sum of $f$ on the two folds, padded with zeros.

Choose $Q$ to consist of the coordinate axes with $r_j^2>1/2$ for $S$. Write $k=\dim Q\le3$. On these rows use the deficits $x_j=1-r_j^2$ and the function $H(x)=\sqrt{1-x}-(1-x)$. On the other rows use $x_j=r_j^2$ and $G_0(x)=\sqrt x-x$. Both functions are concave on $[0,1/2]$, vanish at zero and equal $d/2$ at $1/2$. Their sums on the corresponding rows give $D(S)$ since $\sum_j r_j^2=2$. For fixed sum, both costs are minimized by filling the largest entries first up to their common cap, by concavity. Also $H(x)+G_0(x)=f(\arcsin\sqrt x)$ there.

* For $k=0$ the low rows have total two, so $D(S)\ge2d$.
* For $k=1$ the high deficit is $\mu=\sin^2\theta<1/2$, with $\theta$ the angle from the axis to $S$. The low sum is $1+\mu$, giving $D(S)\ge d+f(\theta)$. Deleting a dimension and rotating by $\theta$ gives $z\ge p-\theta$ by [clipped angular transport](principal-angles.md), checked in [the principal review](../../reviews/principal/review.md).
* For $k=3$, let $\theta_1\ge\theta_2$ be the angles from $S$ to $Q$ and $\mu=\sum_i\sin^2\theta_i<1/2$. The high and low sums are $1+\mu,\mu$, giving $D(S)\ge d+f(\arcsin\sqrt\mu)\ge d+f(\theta_1)$. The plane in $Q$ of principal vectors paired with $S$ has every direction within $\theta_1$ of a direction in $S$. Every unit vector of $S$ makes angle $\alpha$ with $T$, since the two ordinary angles coincide. Thus the two angles from that plane to $T$ lie in $[\alpha-\theta_1,\alpha+\theta_1]$. Extending it to $Q$ preserves at least one angle in this interval by interlacing of the compressed projection onto $T$. This gives $z\ge p-\theta_1$.

Each case gives $D(S)\ge A_p(2p-z)$. It remains to handle $k=2$.

### Two high rows

Write $\theta_1\ge\theta_2$ for the angles from $S$ to $Q$, $\mu_i=\sin^2\theta_i$, and $\mu=\mu_1+\mu_2<1$. The high and low sums are both $\mu$. Each entry in either list is at most $\mu_1$. Indeed they are the diagonals of $I_Q-P_QP_SP_Q|_Q$ and $P_{Q^\perp}P_SP_{Q^\perp}|_{Q^\perp}$, both having largest eigenvalue $\mu_1$. If $\theta_1\le\ell$, concentrate each list at $\mu_1,\mu_2$ to get
$$
 D(S)\ge f(\theta_1)+f(\theta_2).
$$
If $\theta_1>\ell$, concentrate at $1/2,\mu-1/2$ to get
$$
 D(S)\ge d+f(\arcsin\sqrt{\mu-1/2})\ge d+f(\theta_1-\ell+\theta_2).
$$
For the last step put $t=\theta_1-\ell$. Since $\mu<1$ gives $t+\theta_2<\ell$, we have
$$
 \sin^2(t+\theta_2)-\sin^2\theta_2
 =\sin t\sin(2\theta_2+t)\le\sin t\cos t=\mu_1-1/2.
$$

If $\theta_1\le p$, angular transport gives $2p-z\le\theta_1+\theta_2$, as needed. Suppose $\theta_1>p$. We claim
$$
 z\ge p-\theta_2-(\theta_1-\ell)_+ . \tag{6}
$$
For the ordinary angles $\beta_1\ge\beta_2$ from $Q$ to $T$, a direction in $Q$ within $\theta_2$ of $S$ gives $\beta_1\ge\alpha-\theta_2$ and $\beta_2\le\alpha+\theta_2$. If both angles are at most $\ell$, the first inequality gives (6). If both are at least $\ell$, use the second. When they straddle $\ell$, use
$$
 \beta_1-\beta_2\le|\beta_1-\alpha|+|\beta_2-\alpha|\le\theta_1+\theta_2 .
$$
The second inequality is [the angular motion argument](deterministic-planes.md), checked in [the plane review](../../reviews/planes/review.md), applied to the ordinary angle function $|\beta-\alpha|$. In that argument the trace test is $|\arccos\sqrt{\lambda}-\alpha|$. Its slopes in the angle variable have magnitude one. Smoothing the slopes near the endpoints and at $\alpha$ gives the same derivative bound, and the comparison at $S$ is zero. Thus the sum of the folds in this case is at least $\pi/2-\theta_1-\theta_2$, which still gives (6) after capping. The bounds on $D(S)$ now give $A_p(2p-z)$ also when $\theta_1>p$, proving (5).

## Combining the two prices

Apply (2) to each transformed target after division by $s_t$. The integer second-moment bound gives $E_t\ge D(S_t)+(a-1)f(\eta(u_t))$, where $u_t$ is the larger-scale direction. For any such pair of directions on one principal plane, $\eta(u_1)+\eta(u_2)\ge p$ by the angle triangle inequality and the fact that two coordinate lines are equal or orthogonal. By (5), every policy therefore pays at least the costs of **three** allocations of angle $p$, with weights $1,1,a-1$ on each task. The first two allocations arise by taking the two concentrated shares summing to $z$ on task 2 and their complementary shares on task 1. The third takes any division dominated by the two $\eta$ values. These are lower bounds, with no assertion that all three allocations can be attained independently.

Concavity gives $f(x)+f(p-x)\ge w$, hence $E_1+E_2\ge(a+1)w$. Giving both planes to one task or the other realizes the endpoints by (3) of the weighted note, and mixing proves the randomized formula.

For $a\ge2$ every weight $b'$ of the three allocations is at least one. Spending $y=b'f(x)$ on task 2 saves $b'[w-f(p-I(y/b'))]$ on task 1. The function $g(y)=w-f(p-I(y))$ on $[0,w]$ is increasing convex and vanishes at zero, so $b'g(y/b')\le g(y)$. For total spend at most $B\le w$, superadditivity bounds total savings by $g(B)$. This proves the first branch of (1). Exchanging the tasks and inverting gives the last. Both constructions use one smaller plane split and one whole larger plane.

The rank-two estimate allows extra ambient coordinates and arbitrary private widths. The proof of (5) uses equal **ordinary** angles so that every direction in one image has the same angle to the other. The same-order theorem leaves unequal ordinary angles and general nonproportional scales open. It treats the stated free-transform model within the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay

Run `python3.11 -B check_same_order.py` beside the [weighted plane checker](check_weighted_planes.py) and compare to [the transcript](check_same_order.txt). The exact checks enumerate all plane candidates and integrate a shared uniform draw for six same-order policies and the opposite-order separating point. For $a=2$, $s_1=s_2=1/2$, $p=\arctan(3/4)$ the same-order task losses at the first whole-plane breakpoint are $(13/20,9/20)$. Opposite order gives $(9/20,9/20)$. Both separate floors are $1/4$.

The numerical checks use seed 734921, tolerance $5\cdot10^{-7}$ and 1,200 orthonormal frames in dimensions four through nine. They exercise the row estimate, the two image bounds, the ordinary angle comparison on two high rows and the combined linear inequality, including every high-row case and both sides of $\theta_1=\ell$. They illustrate the calculations. The proofs do not depend on numerical sampling.
