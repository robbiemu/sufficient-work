# When one budget comparison determines the plane order

Consider two rank-two products with singular scales $s_t(a_t,1)$, $a_t\ge1$, in the [free-axis shared-factor ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model). The positive scales satisfy $s_t a_t\le1$. Two mutually orthogonal principal planes reduce both output Grams. Put the two larger singular directions on the same plane. Both **ordinary** principal angles equal $\alpha\in(0,\pi/2)$. The private widths and output dimension are arbitrary. Write

$$
p=\min(\alpha,\pi/2-\alpha),\quad f(x)=\cos x+\sin x-1\quad(0\le x\le\pi/4),\quad
w=f(p),\quad I=f^{-1},\quad F(y)=f(p-I(y)),\quad g(y)=w-F(y)\quad(0\le y\le w).
$$

The normalized excess is $E_t=(D_t-N_t)/s_t$ with $N_t=\|C_t\|_*-\|C_t\|_F^2$. Constrain $E_2\le B$. Every plane pair with shares $x,y$ on task 2 is attainable at

$$
 (E_1,E_2)=\big(a_1 f(p-x)+f(p-y),\ a_2 f(x)+f(y)\big),\qquad 0\le x,y\le p. \tag{1}
$$

This uses common axes in the two planes, private rotations separating the singular columns, and a single partial-identity inner lift followed by adjacent in-range rounding. Opposite ordinary angles on different planes fall outside the equal-ordinary-angle hypothesis. Write $A=a_1$ and $r=a_2$ below.

## Exact budget intervals and an all-budget test

**Initial interval.** For every $A,r\ge1$ and $0\le B\le w$ the minimum is

$$
 (A+1)w-\max\{g(B), A g(B/r)\}. \tag{2}
$$

Exchanging the tasks gives the terminal part of the frontier wherever the optimum on task 1 is at most $w$. For proportional ratios $A=r\ge1$, (2) simplifies to $Aw+F(B)$, and the exchanged interval is $rw\le B\le(r+1)w$, with value $F(B-rw)$.

**Larger plane first.** Task 2 can optimally spend on the larger plane first at **every** budget if and only if

$$
 A g(w/r)\ge w. \tag{3}
$$

Under (3), the exact first excess is

$$
 \begin{cases}
 w+A F(B/r),&0\le B\le rw,\\
 F(B-rw),&rw\le B\le(r+1)w,\\
 0,&B\ge(r+1)w.
 \end{cases} \tag{4}
$$

Swapping tasks gives the companion condition $r g(w/A)\ge w$ for task 2 to spend on the smaller plane first at every budget. The two conditions allow a tie when both scales on each task are equal. Below zero the budget is infeasible. A zero fold gives simultaneous floors. When both tests fail the preferred order depends on budget or on ties. The proofs below leave some interiors in that regime open.

**Conditional randomized axes.** For all $A,r\ge1$ and all the stated angles, the frontier is the lower convex boundary of the four points in (1) obtained at $x,y\in\{0,p\}$, followed by zero. Equivalently, charge each plane linearly between its endpoints and spend on task 2 in decreasing order of $A/r$ and $1$. A mode bit selects between the two adjacent endpoint configurations, with both sets of axes supplied.

## What the coordinate rows and the leading lines cost

We use two estimates of [the saved rank-two argument](../../../tc-overnight/shared/theory/same-order.md), also checked in its [internal review](../../../tc-overnight/reviews/alignment/review.md). In any actual common output axes let $S_t$ be the task image, $u_t$ its unit singular direction in the first plane, and define

$$
 d_t=\sum_j\|P_{S_t}e_j\|_2-2,\qquad
 \eta_t=\min\{p,\arccos\|u_t\|_\infty\},\qquad b_t=f(\eta_t).
$$

The row estimate gives $E_t\ge d_t+(a_t-1)b_t$. The image estimate gives $d_1+d_2\ge2w$ and, more sharply,

$$
 d_1\ge2w-g_2(d_2),\qquad
 g_2(d)=\begin{cases}g(d)&0\le d\le w,\\ w+g(d-w)&w\le d\le2w,\\ 2w&d\ge2w.\end{cases} \tag{5}
$$

Indeed the two row costs dominate two complementary divisions of $p$ with unit weights. Concentrating the shares yields (5). The angle between the leading lines is $\alpha$, and coordinate lines are equal or perpendicular. Thus $\eta_1+\eta_2\ge p$, giving $b_1\ge F(b_2)$ and $b_1+b_2\ge w$. Capping at $p$ preserves these inequalities.

There is a stronger coupling when $d_t<w$. The high-row argument in the same estimate gives a coordinate two-space $Q$ whose largest ordinary angle to $S_t$ is at most $I(d_t)$. Indeed the zero-, one-, and three-high-row cases already cost $\sqrt2-1$, as does the two-row case with a principal angle beyond $\pi/4$. In the remaining case $d_t$ bounds the sum of $f$ on the two ordinary angles. Every unit vector in $S_{3-t}$ has angle $\alpha$ to $S_t$. Its angle to $Q$ differs from $\alpha$ by at most $I(d_t)$, since the unit spheres of $Q$ and $S_t$ are within that spherical distance in both directions. A coordinate line in $Q$ or $Q^\perp$ therefore makes angle at least $p-I(d_t)$ to $u_{3-t}$. In particular $b_{3-t}\ge F(d_t)$.

If $d_t<b_t$, then $d_t<w$. Assign the larger plane a share $I(d_t)$ on task $t$ and its complementary share on task $3-t$. Each leading line pays for its share. The first row budget is exactly $d_t$. The opposite row budget satisfies $d_{3-t}\ge w+F(d_t)$ by (5), so it pays for the complementary share and the entire smaller plane. This constructs a pair in (1) no more expensive on either task. For any realized pair in (1), disjoint plane supports give $d_t=f(x_t)+f(y_t)\ge b_t=f(x_t)$ for the corresponding shares. Thus it suffices in every lower-bound proof to treat

$$
 d_1\ge b_1,\qquad d_2\ge b_2 . \tag{6}
$$

Taking arbitrary positive prices $\lambda_1,\lambda_2$, put $\mu=\min(\lambda_1,\lambda_2)$ and $\nu=\min(\lambda_1 A,\lambda_2 r)$. Then $\nu\ge\mu$ and (6) gives

$$
 \sum_t\lambda_t E_t\ge \mu(d_1+d_2)+(\nu-\mu)(b_1+b_2)\ge(\mu+\nu)w. \tag{7}
$$

To see the first inequality, write each term as the sum of $\lambda_t(d_t-b_t)$ and $\lambda_t a_t b_t$ in the lower bound. The right side is the minimum price of the four whole-plane points, for each choice of prices. Averaging (7) proves the conditional randomized converse. The neighboring endpoint mixtures attain it.

## Initial budgets

At $B\le w$, (5), $b_1\ge F(b_2)$ and (6) bound the saving $(A+1)w-E_1$ by $g(d_2)+(A-1)g(b_2)$. The feasible pair belongs to the triangle

$$
 0\le b_2\le d_2,\qquad d_2+(r-1)b_2\le B .
$$

The function $F$ is decreasing, concave and an involution. The function $g$ is increasing and convex, with endpoints $0,w$. The maximum of the displayed saving bound occurs at a vertex of the triangle. The two nonzero vertices give $g(B)$ and $A g(B/r)$. Allocating all the spend to the smaller or larger plane respectively attains both candidates, proving (2). This includes $r=1$, $B=0$, and $p=\pi/4$ by continuity and compactness. When $A=r$, convexity and $g(0)=0$ give $A g(B/A)\le g(B)$.

## Two scalar properties of the cost curve

Write $c=\cos p$, $s=\sin p$, $k=c-s\ge0$. Direct substitution gives

$$
 F(y)=c\sqrt{1-2y-y^2}+s(1+y)-1,\qquad g(y)=c(1-\sqrt{1-2y-y^2})-s y .
$$

For $r\ge1$, $g(y)/g(y/r)$ increases weakly with $y\in(0,w]$. Indeed $1-\sqrt{1-u}$ has positive power-series coefficients for all positive powers. Substituting $u=2y+y^2$ and subtracting $sy$ leaves a nonnegative series with first coefficient $k$. Hölder's inequality makes $v\mapsto\log g(e^v)$ convex, since any such nonnegative series is a sum of exponentials in $v$. Its forward differences increase. Continuity treats $w=\sqrt2-1$ and $g$ is positive on $(0,w]$ even at $k=0$.

There is a complementary inequality at the other end. Set $P(z)=F(w-z)$ for $0<z\le w$. The ellipse equation for $t=P(z)$ is

$$
 z+2st+2ck\,t/z+t^2/z=2c . \tag{8}
$$

It follows by squaring $1+F(y)-s(1+y)=c\sqrt{2-(1+y)^2}$ at $y=w-z$. The left side of (8) is strictly increasing in $t>0$ and equals $z<2c$ at zero. Consequently its sublevel set is exactly $0<t\le P(z)$. In $(\log z,\log t)$ the left side is a sum of exponentials of affine functions with nonnegative coefficients. Its sublevel set is convex, so $v\mapsto\log P(e^v)$ is concave. For any $0<\gamma<1$ this proves that $P(\gamma z)/P(z)$ increases weakly with $z$. Both scalar facts use positive finite ratios on their stated open domains.

## Middle budgets and the criterion

Suppose (3) holds. Convexity gives $g(w/r)\le w/r$, so $A\ge r$. The case $r=1$ up to $rw$ follows from (2). For $r>1$ and $0\le B\le rw$ put $x=B/r$. By (5) and (6), a policy saves at most

$$
 \Phi_B(u)=(A-1)g(u)+g_2(B-(r-1)u),\qquad 0\le u=b_2\le x . \tag{9}
$$

Here $d_2\le B-(r-1)u$ and $g_2$ is increasing. The right side is convex on each of its at most three pieces. Its maximum occurs at an endpoint or where $d=B-(r-1)u$ equals $w$ or $2w$. We bound every such value by the larger-plane saving $A g(x)$.

* At $u=x$ there is equality.
* At $u=0$, the increasing ratio $g(y)/g(y/r)$ and (3) give $g(y)\le A g(y/r)$ for $y\le w$. For $B>w$ apply this separately to the whole and residual portions of $\min(B,2w)$, each of size at most $w$. Convexity and $g(0)=0$ give $g(y_1)+g(y_2)\le g(y_1+y_2)$ in the domain. Monotonicity then gives $g_2(B)\le A g(x)$.
* At $d=w$ put $z=w-u$ and $\gamma=1-1/r$, so $x=w-\gamma z$. By (8), $P(\gamma z)/P(z)\le P(\gamma w)/P(w)=1-g(w/r)/w\le1-1/A$. Replacing $P(z)$ by $g(w)-g(u)$ gives $w+(A-1)g(u)\le A g(x)$. The zero case $z=0$ holds directly.
* At $d=2w$ first apply the $d=w$ bound at the same $u$ and $x'=u+(w-u)/r$. Now $x=x'+w/r\le w$, so $A(g(x)-g(x'))\ge A g(w/r)\ge w$. This funds the second whole unit in (9).

This proves the first line of (4). For $rw\le B\le(r+1)w$ the proposed first excess is at most $w$. Whenever the actual $E_1$ lies in that range, (2) with exchanged tasks bounds $E_2$ below by $rw+F(E_1)$. Indeed $r g(E_1/A)\le(r/A)g(E_1)\le g(E_1)$. Inverting proves the second line. Larger $E_1$ already meet the lower bound. The planes attain each line of (4). Finally at $B=w$ the whole smaller-plane policy costs $A w$ on task 1. Larger-plane-first can match or improve that value only when (3) holds. This proves necessity and also explains why a single comparison decides the order.

## An exact middle budget and its boundary

Take $p=\pi/4$, $r=13(\sqrt2-1)/4$ and $A=4$. The angle $t$ with cosine and sine $(12,5)/13$ satisfies $f(t)=w/r$. Its residual charge is $12\sqrt2/13-1$, giving $g(w/r)=\sqrt2/13$. The test (3) follows from $13>9\sqrt2$. At the middle budget $B=39(\sqrt2-1)/34$ spend the entire budget on the larger plane at the angle with cosine and sine $(15,8)/17$. The other task pays $w+4(15\sqrt2/17-1)$, exactly. Both the $45$-degree angle and the task-2 ratio below two are permitted. With $A=3$ and the same second task, $13<10\sqrt2$ reverses the test. The whole smaller-plane policy strictly beats larger-plane-first at $B=w$. [Exact matrix and budget checks](check.py)

The [saved same-order note](../../../tc-overnight/shared/theory/same-order.md) gave proportional-scale randomized costs and proportional outer arcs for ratios at least two. Its [successor](../../../tc-overnight/shared/theory/same-middle.md) settled every deterministic budget in two acute-angle ranges. The [acute-angle extension](acute.md) below drops the equal-ratio condition in the larger of those ranges. For proportional ratios strictly above one, both priority tests here fail by strict convexity. The remaining deterministic middle budgets include some angles above $\arctan(3/4)$ and some ratios below two. Other quantizers, overload and paid real transforms belong to the wider [settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
