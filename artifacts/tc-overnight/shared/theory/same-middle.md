# All budgets for two equal ordinary angles with the larger scales paired

The same-order example in [the equality note](weighted-equality.md) has the full deterministic plane formula. This closes the middle interval left in [the two-scale estimate](same-order.md). The proof also permits different ratios on the two tasks for smaller angles.

## Statement

Use the model of [the weighted plane note](weighted-planes.md), including in-range adjacent mean-preserving ternary rounding, free fixed transforms, one shared decoded weight, unbiased products and squared Frobenius losses $D_t$. Both products have rank two and operator norm at most one. Suppose two mutually orthogonal principal planes reduce both left Grams. On their respective lines the singular scales of task $t$ are $s_t(a_t,1)$ in that order, with $a_t\ge2$. Assume the two **ordinary** principal angles both equal $p$. Either of the following suffices.

* $0<p\le\pi/6$, with arbitrary $a_1,a_2\ge2$.
* $0<p\le\arctan(3/4)$ and $a_1=a_2=a\ge2$.

Set $E_t=(D_t-\|C_t\|_*+\|C_t\|_F^2)/s_t$, and put
$$
 \ell=\pi/4,\quad f(x)=\cos x+\sin x-1\quad (0\le x\le\ell),\quad
 w=f(p),\quad I=f^{-1},\quad F(y)=f(p-I(y))\quad (0\le y\le w).
$$
For $E_2\le B$ the minimum of $E_1$ is the smallest of the following entries whose interval contains $B$.

| Interval | Candidate |
| --- | --- |
| $0\le B\le w$ | $a_1w+F(B)$ |
| $0\le B\le a_2w$ | $w+a_1F(B/a_2)$ |
| $w\le B\le (a_2+1)w$ | $a_1F((B-w)/a_2)$ |
| $a_2w\le B\le(a_2+1)w$ | $F(B-a_2w)$ |
| $B\ge(a_2+1)w$ | $0$ |

Negative budgets are infeasible. Indeed the plane policies have costs
$$
 \big(a_1 f(p-x)+f(p-y),\ a_2 f(x)+f(y)\big),\qquad 0\le x,y\le p . \tag{1}
$$
They are attainable by the common gauge in [the weighted plane note](weighted-planes.md). At fixed spend the objective is concave in the split of the spend since $F$ is concave. Therefore the minimum within (1) is at a box endpoint, giving the table. For axes randomized under the conditional hypotheses the answer is the lower convex envelope of the four whole-plane points, followed by zero. Each arc is concave and mixing neighboring vertices of the lower envelope attains it with one mode bit and both sets of transforms supplied.

## Reducing the two products to lines

Use transformed coordinates, writing $S_t$ for the images and $u_t$ for the larger-scale singular directions. For unit vectors define $\eta(u)=\min(\ell,\arccos\|u\|_\infty)$. We use (2) and (5) of [the rank-two estimate](same-order.md), SHA-256 `199978ec7308dbd021b65a75b6ac489ac4876b70fff91c1e5583bdeff8f28f99`. In particular
$$
 E_t\ge D(S_t)+(a_t-1)f(\eta(u_t)),\qquad
 D(S)=\sum_j\|P_S e_j\|_2-2.
$$
The two row costs $D(S_t)$ dominate a split of two copies of $p$ with unit weights, and hence sum to at least $2w$.

**A leading line far from every axis.** Suppose $\eta(u_t)\ge p$ and write $D=D(S_t)$ and $t'=3-t$. If $E_t\ge(a_t+1)w$ the all-on-$t$ policy suffices. If $a_t w\le E_t<(a_t+1)w$, then $D\le E_t-(a_t-1)w$. The two unit-weight allocations give
$$
 E_{t'}\ge D(S_{t'})\ge F(E_t-a_t w).
$$
This is realized by putting the larger plane fully on $t$ and splitting the other plane.

If $E_t<a_t w$, then $D\le E_t-(a_t-1)w\le E_t/a_t<w$. In the proof of (5) of the rank-two estimate this forces precisely two rows with $\|P_{S_t}e_j\|_2^2>1/2$. Their coordinate space $Q$ has largest ordinary angle to $S_t$ at most $I(D)$, since all other cases cost at least $d=f(\ell)$ and in this case $D$ bounds the sum of $f$ on the two ordinary angles. Every unit vector of $S_{t'}$ makes angle $p$ with $S_t$, so its angle to $Q$ lies in $[p-I(D),p+I(D)]$. This uses that each unit vector of either of $Q,S_t$ is within $I(D)$ of some unit vector of the other. Coordinate axes lie in $Q$ or $Q^\perp$, so $\eta(u_{t'})\ge p-I(D)$. The two unit-weight allocations also give $D(S_{t'})\ge w+F(D)$. Consequently
$$
 E_{t'}\ge w+a_{t'}F(D)\ge w+a_{t'}F(E_t/a_t).
$$
This is attained at the rightmost bound by splitting the larger plane and putting the smaller plane on $t'$. Thus in all these cases a policy in (1) costs no more on either task.

**Two leading lines near axes.** Now write $\eta_t=\eta(u_t)<p$. We will use
$$
 \eta_1+\eta_2<\pi/2-p. \tag{2}
$$
For $p\le\pi/6$ it holds automatically. For the proportional extension we show below that violating (2) costs at least the answer in the table. Under (2) the leading lines have the same nearest coordinate $e$. Otherwise their angle would be at least $\pi/2-\eta_1-\eta_2>p$.

For each task put $\theta_t=\arccos\|P_{S_t}e\|_2\le\eta_t$, let $r_t$ be the normalized projection of $e$, and take a unit $z_t\in S_t$ perpendicular to $r_t$. We have $\theta_1+\theta_2\ge p$, since every pair of lines in the two images has angle at least $p$. The cross matrix of the frames $(r_1,z_1)$ and $(r_2,z_2)$ is $\cos p$ times an orthogonal two by two matrix, so
$$
 |\langle z_1,z_2\rangle|=|\langle r_1,r_2\rangle|
 \ge \cos(\theta_1+\theta_2)>\sin p .
$$
The line angle of $z_1,z_2$ is therefore between $p$ and $\pi/2-p$, giving $\eta(z_1)+\eta(z_2)\ge p$ by comparison with equal or perpendicular coordinate axes.

The next section proves the following bound when $p\le\pi/6$, and also for the larger allowed angles whenever $E_t<a_t w$.
$$
 E_t\ge a_t f(\theta_t)+f(\eta(z_t)). \tag{3}
$$
When both tasks have this bound, allocate the larger plane using shares bounded by $\theta_t$ and the smaller using shares bounded by $\eta(z_t)$. This gives (1) at no greater costs.

For $p>\pi/6$ we are in the proportional case. If either $E_t\ge aw$, the [outer deterministic intervals](same-order.md) already give a plane policy at no greater costs. Indeed impose $E_t$ as the budget, swapping the tasks if needed.

## A conditional single-task inequality

Suppress the task subscript. We prove (3) whenever $\eta(u)\le\pi/6$, or when $\eta(u)\le\arctan(3/4)$ and $E<a f(\arctan(3/4))$. Let $M$ be the transformed target divided by its least singular value. Its positive singular values are $a,1$. Integrality and unbiasedness give $E\ge\|M\|_{1,e}-(a+1)$. As in [the rank-two estimate](same-order.md), compress the right plane to two columns, preserving the left Gram and never increasing the entrywise sum.

Write $r=c e+s t$ for a unit $t$ perpendicular to $e,z$, using $c=\cos\theta$, $s=\sin\theta$. If $s=0$ any such $t$ works. Choose signs so the leading line is represented by $u=\sqrt{1-n^2}\,r+n z$, $0\le n\le3/5$. Thus
$$
 (1-s^2)(1-n^2)\ge16/25.
$$
Write $\rho=1/a$, $m=\sqrt{1-(1-\rho^2)n^2}$ and $L=(1-\rho^2)\sqrt{1-n^2}/m$. In the basis $r,z$, the two rows of coefficients of the compressed matrix are
$$
 a m(g,h),\qquad b(g,h)\pm m^{-1}(-h,g),
 \quad |b|=a nL,\quad g=\sqrt{1-h^2},\quad 0\le h\le1/\sqrt2 .
$$
Indeed the left Gram gives the first norm and the inner product, and the absolute determinant is $a$. Column permutations and signs give the indicated range of $h$.

Let $X,Y$ be the columns outside row $e$. Their coefficient rows in the basis $t,z$ are the displayed rows with the first multiplied by $s$. The nuclear norm on those rows is at least $a m s+1/m$, using the trace after right rotation and signs. Including row $e$ gives the necessary condition
$$
 m[c(g+h)+s]+\rho(1/m-1)\le 1+E/a. \tag{4}
$$
Also $-hX+gY=\pm z/m$. Use the support function $G$ from the rank-two estimate, so $G(z)=1+f(\eta(z))$ and $G(\xi)\le\|\xi\|_1$. Then
$$
 \|X\|_1+\|Y\|_1\ge G(z)/m+(1-h)\|X\|_2+(1-g)\|Y\|_2 .
$$
Here $\|Y\|_2/a\ge smh$ and
$$
 \frac{\|X\|_2}{a}\ge smg+
 \frac{(g nL-\rho h/m)_+^2}{\sqrt{s^2m^2+n^2L^2}+sm}.
$$
For this last bound use the two orthogonal coordinates and rationalize the increase over $smg$. The zero numerator case needs no remainder, including a zero denominator.

The sum of the $sm$ terms with coefficients $1-h,1-g$, plus $mc(g+h)$ from the pivot, equals $m(c+s)+m h V$, where
$$
 V=\frac{2g[c-s(g+h)]}{1+g+h}.
$$
This follows from $g+h-1=2gh/(1+g+h)$. Since $G(z)\ge1$ and $1-m=(1-\rho^2)n^2/(1+m)$, the desired bound $\|M\|_{1,e}\ge a(c+s)+G(z)$ follows if
$$
 m h V+
 \frac{(1-h)(g nL-\rho h/m)_+^2}{\sqrt{s^2m^2+n^2L^2}+sm}
 \ \ge\ n^2\frac{1-\rho^2}{1+m}(c+s-\rho/m). \tag{5}
$$

The scalar certificate below proves (5) if $(1-s^2)(1-n^2)\ge3/4$, or under (4) with right side strictly below $7/5$.

### Scalar proof and rational certificate

All decimals here are exact rationals. Write $T=(1-\rho^2)(c+s-\rho/m)/(1+m)<.8$, using $m\ge.8$. If $h\ge32 n^2$ then $n^2<.023$ and $m>.988$. In this range $V>.06$. Indeed for $s\le.52$ use $c>.854$, $2g\ge\sqrt2$ and $g+h\le\sqrt2$. For $s>.52$ only the case with (4) bounded strictly by $7/5$ arises. Then $c+s>1.37$ and
$$
 mc(g+h-1)<1.4-.988\cdot1.37<.047.
$$
Thus $g+h<1.06$ and the formula for $V$ again gives the claim. This proves (5) in this range, including $n=0$.

Otherwise set $\lambda=h/n^2\in[0,32]$ and divide (5) by $n^2$. It suffices to check
$$
 m\lambda V+
 \frac{(1-h)(gL-\rho\lambda n/m)_+^2}
 {\sqrt{s^2m^2+n^2L^2}+sm}\ge T . \tag{6}
$$
The [certificate](certify_same_middle.py) checks two covers. Both use $\rho\in[0,1/2]$ and $\lambda\in[0,32]$. The first uses $s,n\in[0,1/2]$ and the product threshold $3/4$. The second uses $s,n\in[0,3/5]$, threshold $16/25$ and (4) strictly below $7/5$. Each square root of a nonnegative rational $x$ uses the grid endpoints $k/10^{10},(k+1)/10^{10}$ where $k=\lfloor\sqrt{\lfloor10^{20}x\rfloor}\rfloor$.

For clarity, subscripts $-,+$ denote interval endpoints. A box is excluded if the product at the lower endpoints misses its threshold or $h_-=\lambda_-n_-^2$ exceeds $1/\sqrt2$. Use $h_+=\min(.708,\lambda_+n_+^2)$, $m_\pm$ from monotonicity in $\rho,n$ with $m_+$ capped at one. In the second cover (4) also excludes a box when
$$
 m_-[c_- (h_-+\sqrt{1-h_-^2})+s_-]+\rho_-(1/m_+-1)\ge 7/5,
$$
with $c_-=\sqrt{1-s_+^2}$ rounded down. Bound $g$ below using $h_+$, and $g+h$ above by its value at $h_+$ up to $1/\sqrt2$ and by $\sqrt2$ thereafter. These give a lower bound for $V$ when the bracket is nonnegative. Subdivide whenever this cannot be established. Bound $T$ above using $1-\rho_-^2$, $m_-$ in the outside denominator, $c+s$ at $s_+$ by monotonicity, and $\rho_-/m_+$ in the subtraction. For $L$ use the separate numerator and denominator bounds and cap $L_+$ at one by $m\ge\sqrt{1-n^2}$. In the second term of (6) use $1-h_+$, $g_- L_-$, $\rho_+\lambda_+ n_+/m_-$ in the subtraction, and all upper endpoints in the denominator. All comparisons use outward bounds. Any box still undecided is bisected along a longest side after scaling the lengths by $(2,2,2,1/4)$. The first cover proves 386 boxes and excludes 57, the second proves 2,786 and excludes 2,002.

## Why the two leading lines can use one coordinate

It remains to justify (2) when $\pi/6<p\le\arctan(3/4)$, $a_1=a_2=a\ge2$, both $\eta_t<p$ and both costs below $aw$. If (2) fails, concavity at fixed sum and monotonicity give
$$
 f(\eta_1)+f(\eta_2)\ge w+f(\pi/2-2p)\ge w+6/25 .
$$
The rank-two estimate thus gives $E_1+E_2\ge(a+1)w+(a-1)6/25$. We show that this is at least the sum of the plane costs at every middle budget $w\le B\le aw$. Smaller budgets already have a plane optimum by [the outer intervals](same-order.md).

On the middle interval the two available objectives are
$$
 H(B)=a F((B-w)/a),\qquad K(B)=w+a F(B/a).
$$
They are decreasing. The fixed point $B_*$ of $H$ in $[w,aw]$ is also a fixed point of $K$, since $F$ is an involution. Existence follows from $H(w)=aw$ and $H(aw)\le aw$. For $B\le B_*$ use $H$ and write $x=I((B-w)/a)$. Then
$$
 B+H(B)=(a+1)w+a[f(x)+f(p-x)-w].
$$
At the fixed point $x_*$ satisfies $f(p-x_*)-f(x_*)=w/a$, so $x_*<p/2$. The bracket increases up to this point by concavity. For $B\ge B_*$ use $K$ and $x=I(B/a)$, which starts at $p-x_*$, so the bracket decreases. Thus it suffices to bound the bracket at $x_*$ by $(1-1/a)6/25$.

The maximum possible bracket $2f(p/2)-w$ increases with $p$ and is bounded by $8/\sqrt{10}-12/5<.13$. This suffices for $a\ge5/2$. Otherwise write $t=p/2-x_*$, so
$$
 \sin t=\frac{w}{2a f'(p/2)}\ge\frac{2}{5\sqrt{17}}.
$$
Here $p>\arctan(8/15)$ gives $w\ge6/17$ and $f'(p/2)\le3/\sqrt{17}$. The drop in the bracket from its maximum is
$$
 2(1+f(p/2))(1-\cos t)\ge(5/\sqrt{17})\sin^2 t
 \ge4/(85\sqrt{17})>.01.
$$
Thus the bracket is below $.12\le(1-1/a)6/25$. This proves that violating (2) cannot improve the table, completing the result.

## Replay and scope

Run `python3.11 -B certify_same_middle.py` beside [the weighted checker](check_weighted_planes.py) and compare with [the transcript](certify_same_middle.txt). The interval test is part of the proof. The separate examples use $p=\arctan(3/4)$, singular lists $(1,1/2)$ in the same order, and both floors $1/4$. Put the smaller plane fully on task 2 and split the larger with $x=\arctan(13/84)$ on task 2. Then $e_2=29/85$ and $e_1=6/17$ in unscaled excesses $e_t=s_t E_t$. The task losses are $(41/68,201/340)$. The exchange of tasks gives the other branch. The replay compares all valid plane candidates and integrates one common uniform draw exactly.

This answers the inner-interval question for this range of angles and scale ratios. It leaves larger angles, unequal angles and general spectra open. The argument uses the stated product-unbiased ternary model and gives no general converse for the other regimes of the [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
