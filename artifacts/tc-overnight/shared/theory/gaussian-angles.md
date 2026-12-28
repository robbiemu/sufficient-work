# How the angle between two Gaussian products changes the error

Use the [separate Gaussian encoders](shared-gaussian.md) with $M_t=u_t$ a unit column and $Y_t$ scalar. Thus $Z_t=(X^\top u_t)Y_t$ and each zero estimate costs 1. Put $c=|u_1^\top u_2|$. Flipping the sign of an output and its estimate if needed lets us take the inner product nonnegative. The rates $R,S_t$ are per sample. The same result applies to $G u_t F_t$ with a row of private factors $F_t$ and the per-row and per-column rates of the full matrix theorem.

## Equal private budgets

Let $S_1=S_2=S$, $b(s)=1-2^{-2s}$, and
$$
 H_c(r)=
 \begin{cases}
 (1+c)b(r)/2,&2^{-2r}\ge (1-c)/(1+c),\\
 1-\sqrt{1-c^2}\,2^{-r},&2^{-2r}<(1-c)/(1+c).
 \end{cases}
$$

**Theorem.** The optimal limiting worst-task loss is
$$
 \min\max(D_1,D_2)=1-\max_{0<\tau\le1}
       \tau H_c(R/\tau)b(S/\tau).
 \tag{1}
$$
Both losses coincide in the construction. Zero on either side gives loss 1. At positive rates the best fraction is unique and obtained by a monotone scalar equation below. For these positive rates the optimal loss decreases strictly with $c$, because $H_c(r)$ increases strictly with $c$ at each positive $r$ and an optimal fraction exists. In particular, aligned directions give $H_1(r)=b(r)$ while orthogonal ones give $H_0(r)=b(r/2)$. The individual standard Gaussian projections, the marginal product distributions and the two individual singular values agree throughout this comparison.

At $R=S=1$, for example, the optimal losses for $c=0,1/2,1$ are approximately $0.61832,0.57476,0.43750$. The first uses a fraction about $0.79924$ and the latter two use every site. For $c=1/2$ the shared error eigenvalues are $1/(2\sqrt3)$ and $\sqrt3/2$ at rate 1. Both private factors explain $3/4$ of their own variance, yielding product loss $1-(3/4)(1-\sqrt3/4)$.

### The best split inside a mode

A mode has shared rate $r$ and private rates $s_1,s_2$. Write $s=(s_1+s_2)/2$, $b_i=b(s_i)$, $\delta=2^{-2r}$. The sum of gains is $\operatorname{tr}(A C)$ where
$$
 C=b_1u_1u_1^\top+b_2u_2u_2^\top .
$$
Write its two largest eigenvalues as $\lambda_+\ge\lambda_-\ge0$, padding by zero if necessary. Let $T=\lambda_++\lambda_-$ and $P=\lambda_+\lambda_-$. The largest sum over $\rho(A)\le r$ is
$$
 W=
 \begin{cases}
 (1-\delta)\lambda_+,&\lambda_-\le\delta\lambda_+,\\
 T-2\sqrt{\delta P},&\lambda_->\delta\lambda_+ .
 \end{cases}
 \tag{2}
$$
In an eigenbasis of $C$, discarding off-diagonal entries from $I-A$ increases or preserves its determinant by Hadamard and preserves the objective. Use error eigenvalues $e_\pm\le1$ with $e_+e_-=\delta$ and set other errors to 1. Minimizing $\lambda_+ e_++\lambda_- e_-$ gives $e_+=\delta$ in the first case and $e_+=\sqrt{\delta\lambda_-/\lambda_+}$ in the second. Zero eigenvalues need no bits.

**At fixed $r,s$ there is a maximizing split that is equal or gives all private bits to one task.** Other splits may tie. It suffices to consider $r,s>0$. Write $d=2^{-2s}$, $V=1-d^2$ and $h=1-c^2$. The identity $(1-b_1)(1-b_2)=d^2$ implies
$$
 V\le T=b_1+b_2\le2(1-d),\qquad
 P=h b_1 b_2=h(T-V).
$$
The endpoints give the one-sided and equal splits respectively. As $T$ increases, $P/T^2$ is nondecreasing because $T\le2V$. Thus $\lambda_-/\lambda_+$ is nondecreasing, so (2) can change only from its first branch to its second.

On the first branch $\lambda_+$ is monotone. In fact
$$
 \frac{d\lambda_+}{dT}=\frac{\lambda_+-h}{\lambda_+-\lambda_-},
 \qquad
 h^2-Th+P=h(h-V).
$$
The numerator cannot change sign if $h(h-V)\ne0$. For $h=0$ we have $\lambda_+=T$, and for $h=V>0$ we have $\lambda_+=V$ throughout. The second branch of (2) is convex in $T$. At a switch, both derivatives of $W$ equal $1-h/\lambda_+$. Consequently a decreasing first branch has no value above the left endpoint, while an increasing first branch can only be followed by a nondecreasing second branch. Convexity on the second branch now proves the endpoint assertion in both cases.

For the equal split the eigenvalues are $b(s)(1\pm c)$, giving mean gain $H_c(r)b(s)$. The maximizing matrix from (2) is symmetric under swapping the two directions, so each task obtains this gain. For $c=0$ choose equal errors on their span. A one-sided split has mean gain $b(r)b(2s)/2$. That is bounded by $H_c(2r)b(2s)/2$, since taking $A=b(r)I$ on the span costs at most $2r$ and gives equal directional captures $b(r)$. Thus a balanced mode of rates $(2r,2s,2s)$ on half the sites and an idle mode on the rest dominate the one-sided **mean** at the same shared rate and the same mean private rate.

The smaller of two gains is bounded by their mean. The preceding replacements give an upper bound by mixtures of balanced modes with budgets $R,S$. Conversely, balanced modes actually give equal gains. It remains to optimize mixtures of $H_c(r)b(s)$.

### Why one balanced mode and idle suffice

Use $x=2r\ln 2$, $y=2s\ln 2$, $B(y)=1-e^{-y}$ and $H(x)=H_c(x/(2\ln 2))$. Set
$$
 \eta(x)=xH'(x)/H(x),\qquad k(y)=y/(e^y-1).
$$
For positive arguments both decrease strictly from 1 to 0. For $k$ this follows by differentiation. Before the switch $x_c=\ln((1+c)/(1-c))$ we have $\eta(x)=k(x)$, taking $x_c=\infty$ at $c=1$. At the switch $H$ and $H'$ are continuous. After it $\eta(x)=x(1-H(x))/(2H(x))$, whose derivative has the sign of $1-x/(2H(x))$. This is negative since $x_c/2\ge c=H(x_c)$ and $H'<1/2$ beyond the switch. The inequality $x_c/2\ge c$ follows by integrating $1/(1-c^2)\ge1$ from zero.

Write $X_0=2R\ln 2$, $Y_0=2S\ln 2$. The derivative in $\tau$ of the gain in (1) has the sign of
$$
 1-\eta(X_0/\tau)-k(Y_0/\tau).
$$
Use $\tau=1$ if this is nonnegative there. Otherwise use the unique zero in $(0,1)$. This gives the maximum among the proposed schedules. To prove a converse for **all** mixtures, we establish a global supporting plane at $(u,v)=(X_0/\tau,Y_0/\tau)$.

Set $q=H(u)e^{-v}$ and
$$
 \psi(x)=\max_{y\ge0}\{H(x)B(y)-qy\}.
$$
For $H(x)\le q$ this is zero. Otherwise the maximizing argument is $y(x)=\ln(H(x)/q)$ and
$\psi=H-q-q\ln(H/q)$. Then
$$
 x\psi'(x)-\psi(x)
 =H(x)B(y(x))[\eta(x)+k(y(x))-1].
$$
The bracket decreases strictly, from positive at the entrance of the active range to negative as $x\to\infty$. Let $x_0$ denote its zero. Hence $\psi(x)/x$ attains its maximum at $x_0$, and $u\ge x_0$.

On each smooth branch write $H'=\nu(a-H)$ with $(a,\nu)=((1+c)/2,1)$ or $(1,1/2)$. In both cases $\nu x\ge H/a$, by $x\ge1-e^{-x}$ or by $x/2\ge H$ above. Therefore $\eta(x)\ge1-H/a$. Also $k(y)\ge e^{-y}$. On $x\ge x_0$ these inequalities give $q/H=e^{-y(x)}\le H/a$. Hence
$$
 \psi''=-\nu H'(1-aq/H^2)\le0 .
$$
Continuity of the first derivative at the switch shows concavity on the whole interval $[x_0,\infty)$. Replace $\psi$ to the left of $x_0$ by the line from the origin to $(x_0,\psi(x_0))$. It dominates there and joins tangentially, yielding a concave upper bound. Its tangent at $u$ proves
$$
 H(x)B(y)\le p x+q y+H(u)B(v)-p u-q v,\qquad p=H'(u)B(v).
$$
Both prices are positive. The constant term is $H(u)B(v)[1-\eta(u)-k(v)]$, zero whenever $\tau<1$. Averaging the inequality at the budgets proves (1), with equality by using the balanced mode $(u,v)$ in natural units on fraction $\tau$ and idle elsewhere.

## Unequal rates and arbitrary loss bounds

The full [six-mode region](shared-gaussian.md) reduces to scalars for these directions. For desired directional captures $a_i\in[0,1)$ let $x=\sqrt{a_1}$ and $y=\sqrt{a_2}$. The least shared rate to have $u_i^\top A u_i\ge a_i$ is $-\tfrac12\log_2 F$, where
$$
 F=
 \begin{cases}
 1-\max(a_1,a_2),&c=1\text{ or }x\le cy\text{ or }y\le cx,\\
 \dfrac{(1-x^2)(1-y^2)-(c-xy)_+^2}{1-c^2},&\text{otherwise}.
 \end{cases}
 \tag{3}
$$
Here $z_+=\max(z,0)$. Use that rate, private rates $s_t$ and gains $a_t b(s_t)$ in the mixture inequalities. A mode meeting lower bounds may overachieve one gain. This is harmless for loss upper bounds. For necessity take the actual captures in every mode.

To prove (3), Hadamard in a basis containing either $u_i$ bounds $\det(I-A)\le1-a_i$. In the first case putting all the capture along the more demanding direction meets the other bound, so this suffices. Otherwise put $U=[u_1,u_2]$, $K=U^\top U$ and $E=U^\top(I-A)U$. We need $0\prec E\preceq K$ with $E_{ii}\le1-a_i$. In the orthonormal coordinates $U K^{-1/2}$ the restricted error determinant is $\det E/\det K$. The complementary Schur factor is at most 1, attained by using identity error on the orthogonal complement with zero cross terms. Thus maximize $\det E$.

Take $E_0$ with diagonal $(1-x^2,1-y^2)$ and off-diagonal $z=(c-xy)_+$. It satisfies $E_0\preceq K$. For $z=0$ it is positive definite and optimal by Hadamard. For $z>0$, suppose by symmetry $y\le x$ and let $t=y/x\in(c,1]$. Then
$$
 x^2+y^2-2cxy<\frac{c}{t}(1+t^2-2ct)\le1-c^2,
$$
where the last inequality uses $(t-c)(1-ct)\ge0$. Thus $E_0$ is positive definite.

Still assuming $z>0$, for any feasible $E$ put $d_i=1-E_{ii}\ge a_i$. The constraint $E\preceq K$ and the arithmetic-geometric mean inequality give
$$
 E_{12}\ge c-\sqrt{d_1d_2}\ge
 z-\frac{y}{2x}(d_1-a_1)-\frac{x}{2y}(d_2-a_2).
$$
Multiplying out the two-by-two adjugate yields
$$
 \det(E_0)\operatorname{tr}(E_0^{-1}(E-E_0))
 \le -(1-cy/x)(d_1-a_1)-(1-cx/y)(d_2-a_2)\le0.
$$
The two positive eigenvalues of $E_0^{-1/2} E E_0^{-1/2}$ therefore sum to at most 2, so their product is at most 1. This proves the maximum and (3).

In particular, for $c=0$ the shared cost splits as $f(a_1)+f(a_2)$ with $f(a)=-\tfrac12\log_2(1-a)$. The entire error region is then obtained by splitting $R=R_1+R_2$ and allowing for each task a gain up to $\max_{0<\tau\le1}\tau b(R_t/\tau)b(S_t/\tau)$. Necessity follows by using the mean shared cost of each direction and the [single-task formula](gaussian-reuse.md). For sufficiency take the product of the two independent mode schedules, using orthogonal shared directions. At $c=1$ the cost is instead $\max(f(a_1),f(a_2))$ and the [ordinary multiplication schedules](gaussian-reuse.md) apply directly.

## Replay and limits

Run `python3.11 -B check_gaussian.py` in this directory and compare with [the saved output](check_gaussian.txt). The [script](check_gaussian.py) includes examples of the active fraction, checks private splits and supporting planes on finite grids, and tests the capture formula on feasible matrices. It also checks the [ordinary multiplication examples](gaussian-reuse.md). Numerical checks illustrate the proofs and do not establish general optimality.

The angle comparison concerns known linear maps and repeated independent Gaussian data. It does not answer the analogous deterministic fixed-book question in [the finite direction model](vector-rays.md). A natural follow-up is whether the two-mode schedule for ordinary multiplication extends to arbitrary angles with unequal private rates.
