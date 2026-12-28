# Two unequal angles with the larger scales on one plane

Proposed partial answer to the [weighted-plane question](../../plans/weighted-planes.md), pending independent review. Use the [free-transform ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with deterministic axes. The products have rank two, operator norms at most one, and two mutually orthogonal common reducing principal planes. Their scales on those planes are $s_t(A_t,1)$, $t=1,2$. The first plane carries both larger scales. Write $\alpha,\beta$ for the respective ordinary line angles and $q,P$ for their folds to $[0,\ell]$, with $\ell=\pi/4$. Assume positive folds. Use

$$
 f(x)=\cos x+\sin x-1,\quad I=f^{-1},\quad d=f(\ell),\quad
 v=f(q),\quad W=f(P),\quad F_a(y)=f(a-I(y))\quad(0\le y\le f(a)).
$$

**Claim.** The table below holds under either hypothesis.

1. $\alpha=q\le \arctan(3/8)$, $q\le P$, and $A_1,A_2\ge2$. In particular $\beta$ can equal $P$ or $\pi/2-P$.
2. $q<\ell$ and, for some $q<L<\ell$, both ratios satisfy
   $$
   A_t\ge\max\left\{\frac{W+f(L)}{f(L)-v},\ \frac{24}{f'(L)\sin\alpha}\right\}. \tag{1}
   $$
   This includes either ordinary representative of either fold and either order of the folds. Taking $L=(q+\ell)/2$ gives a finite threshold for each such pair.

Let $E_t=(D_t-\|C_t\|_*+\|C_t\|_F^2)/s_t$ be the normalized excess. Under $E_2\le B$, the minimum of $E_1$ is the smallest applicable entry.

| Budget | Candidate |
| --- | --- |
| $0\le B\le W$ | $A_1v+F_P(B)$ |
| $0\le B\le A_2v$ | $W+A_1 F_q(B/A_2)$ |
| $W\le B\le W+A_2v$ | $A_1 F_q((B-W)/A_2)$ |
| $A_2v\le B\le W+A_2v$ | $F_P(B-A_2v)$ |
| $W+A_2v\le B$ | $0$ |

Negative budgets are infeasible. The [plane construction](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) attains the pairs
$$
 E_t=A_t f(x_t)+f(y_t),\qquad x_1+x_2=q,\quad y_1+y_2=P,\quad x_t,y_t\ge0. \tag{2}
$$
It isolates private singular columns, lifts the common output axes through the weight to get a deterministic partial identity and uses in-range adjacent rounding. At fixed total second spend, the first cost is concave in the spend on one plane since each $F_a$ is concave. Using the available budget up to $W+A_2v$ and taking an interval endpoint gives the table. It remains to dominate every actual policy by some (2). Conditional randomization then gives the lower convex hull of the four whole-plane points followed by zero, with one mode bit for each interpolated budget.

## Common estimates

In the actual transformed axes write $S_t$ for the image and $u_t,v_t$ for its first and second unit singular directions. For a line $u$ put $\eta(u)=\min(\ell,\arccos\|u\|_\infty)$. Use $\eta_t=\eta(u_t)$,
$$
 b_t=f(\eta_t),\qquad d_t=\sum_j\|P_{S_t}e_j\|_2-2,\qquad
 E_t\ge d_t+(A_t-1)b_t . \tag{3}
$$
The last inequality is the [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md#a-rank-two-estimate). It uses the integer output second-moment bound under product unbiasedness. In particular for the normalized transformed matrix $M_t$ of singular values $A_t,1$ we have $\|M_t\|_{1,e}\le A_t+1+E_t$.

For any two lines with ordinary angle $\gamma$, the sum of their $\eta$ values is at least the fold of $\gamma$. Indeed nearest coordinate lines are equal or perpendicular, and a capped distance already suffices. We repeatedly use this for residual lines $z_t$. If the costs cover $A_t f(\xi_t)+f(\eta(z_t))$ with $\xi_1+\xi_2\ge q$, choose any $x_t\le\xi_t$ totaling $q$. The released costs $R_t=A_t[f(\xi_t)-f(x_t)]$ can extend the light shares beyond $\eta(z_t)$. It suffices that
$$
 \sum_t \big(\eta(z_t)+R_t\big)\ge P \tag{4}
$$
because $f'\le1$. One can instead extend by lengths $h_t\le\ell$ with $f(h_t)\le R_t$, by subadditivity of $f$ on its domain.

## First range

Here $q\le P$. For $s=3-t$ the [row lemma](../../reviews/principal-angles/row-geometry.md) and [angle bound](../../reviews/principal-angles/review.md#perturbing-and-folding-the-angles) give
$$
 d_s\ge F_P(d_t)\quad(d_t\le W),\qquad
 d_s\ge W+F_q(d_t),\quad b_s\ge F_q(d_t)\quad(d_t\le v). \tag{5}
$$
Indeed a coordinate two-space is within total ordinary angular distance $I(d_t)$ of $S_t$. The row norms of a frame of $S_s$, split into this space and its complement, bound the two block nuclear norms. After subtracting two this charges $f$ on the new folds. Their total shortening is at most $I(d_t)$. When this is at most $q$, concentrating all shortening on $q$ saves the most by concavity. Also $u_s$ makes angle $q$ with $S_t$, so its distance to any coordinate line is at least $q-I(d_t)$, by considering both coordinate blocks.

If $d_t<\min(b_t,v)$, (3) and (5) pay for $x_t=I(d_t)$ and $y_s=P$. Hence assume $d_t\ge\min(b_t,v)$ for both tasks, giving $E_t\ge A_t\min(b_t,v)$.

**Both leading lines have $\eta_t\ge q$.** Either task can pay for the whole first plane. If one can pay $W$, give it the second plane and the other task the first. Otherwise take $d_t\ge d_s$. By (5), $d_t\ge f(P/2)$. The decreasing concave involution $F_P$ has derivative $-1$ there, so
$$
 F_P(d_t)-F_P(E_t)\ge E_t-d_t\ge v.
$$
Thus $E_s\ge F_P(d_t)+(A_s-1)v\ge A_s v+F_P(E_t)$, as needed.

**One leading line has $\eta_t<q$.** Take its nearest coordinate $e$. The angle of $u_s$ to $e$ is below $2q<\ell$, so $e$ is also its nearest coordinate. First handle $\eta_s>L_0=\pi/6$. Then $b_t>f(L_0-q)$ and $E_s\ge A_s v$. We can assume $E_t<W$, whence $2 f(L_0-q)<W\le d$ and $q>L_0/2$. On $[L_0/2,q_0]$ with $q_0=\arctan(3/8)$,
$$
 v+f(L_0-q)>d,\qquad
 f(L_0)-v+f(L_0-q)>2 f(\ell/2)-d. \tag{6}
$$
The left sides decrease, so it suffices to check $q_0$. There $v=11/\sqrt{73}-1$ and $f(L_0-q_0)=(11+5\sqrt3)/(2\sqrt{73})-1$. Hence $d_t\le E_t-b_t<v$. Using (5), $d_s\ge W+v-d_t$. It follows that
$$
 E_s-A_s v \ge W-E_t+b_t+b_s-v\ge F_P(E_t).
$$
The last step uses (6) and $z+F_P(z)-W\le 2f(P/2)-W\le 2 f(\ell/2)-d$, by concavity and then monotonicity in $P$.

**Both leading lines are within $L_0$ of $e$.** Write $r_t$ for the normalized projection of $e$ into $S_t$, $\theta_t=\angle(e,r_t)$ and $z_t$ for its perpendicular in $S_t$. The [conditional single-task bound](../../../tc-overnight/shared/theory/same-middle.md#a-conditional-single-task-inequality) for $\eta_t\le L_0$ and $A_t\ge2$ gives $E_t\ge A_t f(\theta_t)+f(\eta(z_t))$. Its [reviewed scalar certificate](../../../tc-overnight/reviews/middle/review.md#the-conditional-estimate-and-interval-proof) applies separately in each image.

Let $\lambda=\angle(r_1,r_2)$ and $\gamma=\angle(z_1,z_2)$, using ordinary line angles. Then
$$
 \theta_1+\theta_2\ge\lambda\ge q+|\gamma-\beta|. \tag{7}
$$
To see the second inequality put $a=\cos q\ge b=\cos\beta$, $D=\cos\lambda$, $J=\cos\gamma$. Rotate the paired singular frames by angles $t_1,t_2$ to the new frames, changing the signs of $z_t$ if necessary. The signed diagonal entries of the new cross matrix have sum $(a+b)\cos(t_1-t_2)$ and difference $(a-b)\cos(t_1+t_2)$. Thus $D+J\le a+b$, $|D-J|\le a-b$, $J\le a$. For $J\ge b$, concavity of $\arccos(a+b-J)+\arccos J$ on $[b,a]$ gives $\lambda+\gamma\ge q+\beta$. For $J\le b$, $D\le a-b+J$. The decrease from $a$ to $a-b+J$ increases $\arccos$ at least as much as the equal decrease from $b$ to $J$, giving $\lambda-q\ge\gamma-\beta$.

Choose $x_t\le\theta_t$ totaling $q$. Each $h_t=\theta_t-x_t$ satisfies $f(h_t)\le A_t[f(\theta_t)-f(x_t)]$. Indeed for $0\le x<\theta\le L_0$, $x\le q_0$,
$$
 \frac{f(\theta-x)}{f(\theta)-f(x)}
 =\frac{\cos(\ell+(\theta-x)/2)}{\cos(\ell+(\theta+x)/2)}
 \le \frac{f(L_0-q_0)}{f(L_0)-f(q_0)}<2 .
$$
The ratio increases weakly in both arguments by logarithmic differentiation. By (7) the two lengths cover any loss of the second fold, since folding is 1-Lipschitz. The subadditive version of (4) proves (2).

## Second range

This argument uses neither the order of the folds nor a shared nearest coordinate. We can assume $E_t<A_t v+W$ on both tasks since otherwise one can pay for both planes. By (1) and (3), $\eta_t<L$. Write $e_t$ for the nearest signed coordinate, oriented so $u_t\cdot e_t>0$. As before $r_t$ is its normalized projection into $S_t$ and $z_t$ is the perpendicular there.

**Aligning a private row.** Suppress $t$ temporarily. [Right-plane compression](../../../tc-overnight/shared/theory/nuclear-axes.md) reduces $M$ to two columns preserving its left Gram without increasing its entrywise sum. The row at $e$ has length at least $A\cos L$, and
$$
 2 A\cos L>A(1+v)+1+W>\|M\|_{1,e}
$$
by $2\cos L-1-v>f'(L)$ and (1). It therefore outweighs all other Euclidean row lengths together. A private rotation aligning this row to a column cannot increase the sum. If it turns by a folded angle $x$, the saving on this row is its length times $f(x)$ and each other row increases by at most its length times $f(x)$ by the triangle inequality for the entrywise norm under rotation.

Write $\rho=1/A$, $a=e\cdot u$, $b=e\cdot v_t$ where $v_t$ denotes the second singular direction. After alignment the columns of $M/A$ can be written
$$
 X=\frac{a u+\rho^2 b v_t}{\sqrt{a^2+\rho^2 b^2}},\qquad Y=\mu z,\qquad
 \mu=\frac{\rho\sqrt{a^2+b^2}}{\sqrt{a^2+\rho^2 b^2}} .
$$
The first follows by applying the left Gram to $e$ and dividing by the row length, and the second by the area of the two columns. Let $C=\|X\|_2$ and $\xi=\angle(X,e)$. We have
$$
 \cos\xi=\frac{a^2+\rho^2 b^2}{\sqrt{a^2+\rho^4 b^2}},\qquad
 a\le\cos\xi\le a+\rho^2 b^2/a,\qquad 0\le\xi\le\eta<L .
$$
Since $C^2+\mu^2=1+\rho^2$, $\rho\le\mu\le\sqrt2\rho$ and $C\ge a>1/\sqrt2$, we get
$$
 (1-C)\sqrt2\le\mu-\rho
$$
by $\sqrt2(\mu+\rho)\le1+C$ for $\rho\le1/2$. Bounding $\|X\|_1$ by $C(\cos\xi+\sin\xi)$ from below and $\|z\|_1$ by $1+f(\eta(z))$ gives
$$
 E_t\ge A_t f(\xi_t)+f(\eta(z_t)). \tag{8}
$$

**How much angle is available.** Let $H$ be the first principal plane, $h_t=\|P_{H^\perp} e_t\|_2$, and $T=\sum_t h_t^2/\sin\eta_t$, with a zero summand at $\eta_t=0$. We claim
$$
 \xi_1+\xi_2-q\ \ge\ (\sin\alpha) T/8. \tag{9}
$$
Indeed for $s=3-t$ the magnitude of the component of $e_t$ along the line in $H$ perpendicular to $u_t$ is $\sqrt{\sin^2\eta_t-h_t^2}$. Its shortfall from $\sin\eta_t$ is at least $h_t^2/(2\sin\eta_t)$, interpreted as zero at zero. Multiply the latter by $\sin\alpha$ and call it $k_t$. If the nearest coordinates coincide as lines, then $\cos\eta_s\le\cos(\alpha-\eta_t)-k_t$, so $\eta_s\ge|\alpha-\eta_t|+k_t$ by the cosine Lipschitz bound. For distinct coordinates put $\omega=\angle(e_t,u_s)$. Then $\omega\ge\pi/2-\eta_s$ and $\cos\omega\ge\cos(\alpha+\eta_t)+k_t$, so $\omega\le\alpha+\eta_t-k_t$. In either case $\eta_1+\eta_2-q\ge k_t$. Averaging gives a lower bound $(\sin\alpha)T/4$.

From the formula for $\cos\xi$, $|b|\le h_t$ and concavity of sine on $[0,\ell]$,
$$
 \eta_t-\xi_t\le\frac{2(\cos\xi_t-\cos\eta_t)}{\sin\eta_t}
 \le \frac{2}{A_t^2\cos L}\frac{h_t^2}{\sin\eta_t}.
$$
At zero the difference is zero. The coefficient is at most $\sin\alpha/8$ by (1), proving (9).

**What the second angle can lose.** Put $n_t=|z_t\cdot u_t|=|e_t\cdot v_t|/\|P_{S_t}e_t\|_2\le h_t/\cos L$. With $\gamma=\angle(z_1,z_2)$, $\cos\gamma$ is the absolute value of
$$
 \cos\beta\sqrt{1-n_1^2}\sqrt{1-n_2^2}\ \pm\ \cos\alpha\, n_1 n_2 .
$$
If $\gamma<P$, then
$$
 \tfrac12(\beta-\gamma)\sin\beta
 \le\cos\gamma-\cos\beta
 \le(1-\cos\beta)n_1n_2\le(\sin\beta)n_1n_2 .
$$
The first inequality integrates the sine chord and the second uses $\sqrt{1-n_1^2}\sqrt{1-n_2^2}+n_1n_2\le1$. If $\gamma>\pi/2-P$, then
$$
 (\gamma-\pi/2+P)/\sqrt2\le\cos\beta-\cos\gamma
 \le\tfrac32(n_1^2+n_2^2)
$$
by $\pi/2-P\ge\max(\beta,\ell)$ and $\sqrt{1-x}\ge1-x$. Thus any fold deficit is at most $3(n_1^2+n_2^2)/\sqrt2\le3T$, using $\sin L\le1/\sqrt2$ and $\cos^2 L\ge1/2$. Choosing $x_t\le\xi_t$ totaling $q$, (1) and (9) give
$$
 \sum_t A_t[f(\xi_t)-f(x_t)]\ge
 (\min_t A_t) f'(L)(\xi_1+\xi_2-q)\ge3T .
$$
Now (8) and (4) conclude the proof.

## Examples and scope

With $(\cos\alpha,\sin\alpha)=(35,12)/37$, $(\cos\beta,\sin\beta)=(3,4)/5$ and $A_1=A_2=2$, take the whole second plane on task 2 and give it the first-plane angle $x$ with cosine and sine $(2303,96)/2305$. Then $B=222/461$ lies strictly between $W$ and $A_2v$, and the optimum is $41496/85285$. Exchanging the tasks gives a budget where the other middle candidate wins. The preferred order changes even though the two amplitude lists are identical.

For (1) take ordinary pairs $(3,4)/5$ and $(35,12)/37$, $A_1=A_2=256$ and $(\cos L,\sin L)=(105,88)/137$. Here the first ordinary angle exceeds $\pi/4$ and the second fold is smaller. At $B=57082/925$ the minimum is $9216/125$.

Run `python3.11 -B check.py` beside this note and compare with [the transcript](check.txt). The exact checks cover the scalar cutoffs and both middle choices on explicit matrices. The general claim uses the proofs above. The second range requires a strictly positive gap $\ell-q$, since no $L$ exists at $q=\ell$. Neither argument settles arbitrary ratios or opposite scale orders. Can the dominant-row step be replaced by a two-column estimate valid when several rows are comparable?
