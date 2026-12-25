# Ordinary Gaussian multiplication needs at most two active modes

Keep the [separate Gaussian encoders](shared-gaussian.md) for $G F_1,G F_2$ with a common inner dimension $p$, $m$ rows and $k_t$ output columns. Normalize each expected squared Frobenius loss by $m k_t p$, so the zero estimate costs 1. Use rates $R,S_t$ in bits **per input entry**. The field lengths per independent sample before flooring are $mpR$ and $pk_tS_t$. Rates here differ from the per-vector rates in the main theorem by a factor of $p$.

## The scalar reduction

Write $b(r)=1-2^{-2r}$. Exactly the following pairs of explained fractions $1-D_t$ or better are attainable in the long-block limit. Choose a common finite mixture of nonnegative mode rates $r,s_1,s_2$ satisfying
$$
 \mathbb E r\le R,\quad \mathbb E s_t\le S_t,\qquad
 1-D_t\le \mathbb E[b(r)b(s_t)] .
 \tag{1}
$$
There is no dependence on $m,p,k_t$ in this normalized law.

Indeed, take $M_t=I_p$ in the full matrix result. In each mode diagonalize $A$ and denote its eigenvalues by $a_j$. Let $d_{tj}$ be the diagonal of $B_t$ in that same basis. The normalized gain is $p^{-1}\sum_j a_jd_{tj}$. Choose a uniform coordinate $j$ as part of the mode and use $r=-\tfrac12\log_2(1-a_j)$ and $s_t=-\tfrac12\log_2(1-d_{tj})$. Hadamard's inequality shows that the private rates cost at most $\rho(B_t)/p$ on average, and the shared cost is exactly $\rho(A)/p$. Conversely each scalar mode is realized by $A=b(r)I_p$ and $B_t=b(s_t)I_p$. Six modes suffice by the same compactness and reduction as in the main theorem.

## A smaller search for every second-loss budget

Assume $R>0$ and $S_1\ge S_2>0$, interchanging task labels if necessary. Every Pareto point of (1) is attained by one of the following schedules. The remainder of the sites, if any, use zero rates. All displayed schedules are feasible. To minimize $D_1$ at $D_2\le d$, maximize the first gain among schedules with second gain at least $1-d$. If there are none, the bound is infeasible.

* **Both tasks together.** A fraction $v\in(0,1]$ uses $(R/v,S_1/v,S_2/v)$. The gains are $v b(R/v)b(S_t/v)$.
* **One task first, then both.** Take fractions $u,v>0$ with $u+v\le1$, choose $0<r_1<r_2=(R-u r_1)/v$, and put
$$
 L=\tfrac12\log_2\frac{b(r_2)}{b(r_1)},\qquad
 \frac{S_2}{v}\le L<\frac{S_1}{v},\qquad
 s=\frac{S_1-vL}{u+v}.
$$
On those fractions respectively use $(r_1,s,0)$ and $(r_2,s+L,S_2/v)$. The gains are
$$
 g_1=u b(r_1)b(s)+v b(r_2)b(s+L),\qquad
 g_2=v b(r_2)b(S_2/v).
$$
Thus at most three continuous parameters suffice, even with unequal rates. If $R=0$ both gains vanish. If $S_2=0$ its gain vanishes, and a single positive mode suffices for the first task.

### Why these schedules suffice

Start with strictly positive weights $w_1,w_2$ on the gains. Use natural rate coordinates $x=2r\ln 2$ and $y_t=2s_t\ln 2$, so $b(r)=B(x)=1-e^{-x}$. The optimum weighted gain as a function of the three budgets is bounded, nondecreasing and concave by time sharing. At positive budgets it has supporting prices $p_0,q_1,q_2\ge0$. Indeed the hypograph is closed by the same limiting argument as in the main theorem. A supporting plane there cannot be vertical at an interior budget, and monotonicity gives the price signs.

The supporting inequality applies to every individual mode. Averaging it over an optimal mixture shows that each positive-weight mode must maximize
$$
 B(x)\sum_t w_t B(y_t)-p_0 x-\sum_t q_t y_t
 \tag{2}
$$
over the nonnegative orthant. Each positively priced budget is fully spent. Some mode has positive gain since all budgets are positive. Increasing its $x$ would improve (2) if $p_0=0$. The same argument with each $y_t$ shows $q_t>0$. Hence all three budgets are spent.

For a given $x>0$, the unique maximizing private choices are
$$
 y_t(x)=\max\{0,\ln(B(x)/a_t)\},\qquad a_t=q_t/w_t .
$$
At $x=0$ both choices are zero. Since each private budget is spent, $0<a_t<1$. The order of the private budgets forces $a_1\le a_2$. The reverse strict inequality would force a strictly smaller average first rate, since the first task has positive rate somewhere. The active sets are therefore nested.

Substitute the maximizing private choices in (2). On a nonempty active set $J$ write $W=\sum_{t\in J}w_t$ and $Q=\sum_{t\in J}q_t$. The first and second derivatives with respect to $x$ are
$$
 B'(x)(W-Q/B(x))-p_0,\qquad
 -B'(x)(W-Q/B(x)^2).
$$
The first derivative is continuous across the thresholds. Within an active interval it first increases then decreases, possibly with one part absent. Consequently there is at most one stationary maximum in that interval, counting its right endpoint if that is a maximum. At a threshold the entering rate is zero, so this convention assigns the point to the smaller active set. When no task is active, (2) decreases strictly. The only possible modes are idle, task 1 alone, and both tasks together, with at most one rate triple for each. The last must occur because $S_2>0$.

With two active modes the formula for $y_1(x)$ gives the rate difference $L$ above in bits. The task 2 threshold implies $S_2/v\le L$, and the strictly positive first rate in the solo mode gives $L<S_1/v$. Spending the budgets yields the stated schedules.

Finally the attainable gain region with componentwise lower bounds is convex and closed, with a compact part in $[0,1]^2$. Each Pareto point has a supporting nonnegative weight pair. For a support with one zero weight, approach it by strictly positive weights giving vanishing weight to the secondary task. Any limit maximizes the primary gain and, among those maximizers, the secondary gain. Indeed each approximate optimizer has secondary gain at least that of the lexicographic optimum by the weighted inequality. Take a subsequence of the at most three modes as in the main theorem. Discard vanishing weights. Every surviving schedule still spends the budgets, since unused bits at a Pareto point could improve a task by increasing a rate on an active mode. If both active modes keep positive weights, $r_2$ stays positive by the shared budget. The bounds $S_2/v\le L\le S_1/v$ then force $0<r_1<r_2$. A surviving solo mode with no gain would waste positive shared rate, so it also keeps $s>0$. An idle limit is merged into idle. This proves the endpoint claim.

### An unequal-rate obstruction

For just one task the same derivative argument gives one active mode and possibly idle. Its optimal gain at positive rates is
$$
 \max_{0<v\le1} v b(R/v)b(S/v).
$$
For $h(z)=z/(e^z-1)$ the derivative in $v$ has the sign of
$1-h(2R\ln 2/v)-h(2S\ln 2/v)$. This expression decreases strictly from 1, so the best fraction is unique. The proof with a single private threshold applies to **every** maximizing mixture. In particular, if that fraction is 1 the shared rate must be constant.

Take $R=S_1=1$ and $S_2=1/2$. The first task alone has $2h(\ln 4)<1$. Its maximum $9/16$ forces $r=1$ almost surely. Then Jensen's inequality on $b(s_2)$ caps task 2 at $3/8$, attained with constant private rate. Yet $h(\ln 4)+h(\ln 2)>1$, so the second task alone has a strictly greater gain by using a fraction below 1. Numerically its best fraction is about 0.79924 and its gain is about 0.38168. This is a conflict caused by reuse even though both products use the identical inner map.

When $S_1=S_2$, the second schedule is impossible and both individual optima coincide in a common schedule. The [angle formula](gaussian-angles.md) describes what becomes of this conclusion when the two tasks observe different directions. The companion [numerical replay](check_gaussian.py) evaluates the unequal-rate example and checks the scalar schedules.

## Sometimes both active modes are necessary

Here is a supported point that no single active mode plus idle can attain. Write $a$ for the zero in $(0.14,0.15)$ of the affine function
$$
 E(a)=-\tfrac3{20}+a\ln(6/5)
   +(\tfrac14-a/3)\ln(5/2)
   -(\tfrac{27}2-20a)(\tfrac1{10}-\tfrac45\ln(9/8)).
$$
One has $E(0.14)>0.000060$ and $E(0.15)<-0.000016$. For example, for each $z>1$ use the first 20 terms of $2\sum_{j\ge0}t^{2j+1}/(2j+1)$ with $t=(z-1)/(z+1)$ for $\ln z$. The remainder is between zero and $2t^{41}/(41(1-t^2))$ by integrating the geometric series. The [replay](check_gaussian.py) checks the signs with rational arithmetic.

Set $w_1=1$, $w_2=27/2-20a$, $a_1=a$, $a_2=4/5$, and $p_0=1/4-a/3$ in (2), with $q_t=w_t a_t$. The modes $x_1=\ln 4$ and $x_2=\ln 10$ have $B$ values $3/4$ and $9/10$. At their optimal private rates both are stationary by substitution. Their second derivatives are negative because $a<(3/4)^2$ in the first interval and $Q/W<4/5<(9/10)^2$ in the second. The first height minus the second is exactly $E(a)$. The first height is
$$
 3/4-a-a\ln((3/4)/a)-p_0\ln 4>0
$$
using $\ln 6<1.8$ and $\ln 4<1.4$. The derivative argument above leaves these two as the only maximizers.

Choose equal fractions of these modes and use their mean rates as budgets. In bits these are
$$
 (R,S_1,S_2)=\frac1{4\ln 2}\left(\ln 40,\ln\frac{27}{40a^2},\ln\frac98\right).
$$
The gains are $(33/40-a,1/20)$. The Lagrangian bound is attained, and all prices are positive. Any other optimal schedule must therefore use only the two maximizing modes and spend the shared budget, which pins both fractions to $1/2$. This example certifies the necessity of both active modes within the scalar representation (1).
