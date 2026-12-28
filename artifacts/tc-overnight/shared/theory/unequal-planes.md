# Deterministic axes for two unequal folded principal angles

With two positive folded angles of any sizes, every feasible budget has an optimum that assigns one whole plane and splits at most the other. Mixing their coordinates cannot improve the answer. With more positive angles the same conclusion follows on both outer budget intervals. All claims concern the product-unbiased finite-grid model with free, deterministic axes.

## Setting and evidence

This extends the question at the end of `artifacts/tc-overnight/shared/theory/principal-angles.md`, SHA-256 `50cdb619eedd793f5bd60b3ec9319e25dcbc32884952280cdf022e44e5799cbb`. I use its clipped bound (1), angular motion argument and attaining construction (2), checked in `artifacts/tc-overnight/reviews/principal/review.md`. The underlying gauge construction in `nuclear-axes.md`, SHA-256 `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f`, is also checked in `artifacts/tc-overnight/reviews/axes/review.md`. The converse below allows unused ambient axes. It needs no universal compression of embedded norms.

Take nonzero products $C_t=AB_t$ with $A$ of size $m\times k$ and $B_t$ of size $k\times n_t$, for $t=1,2$, and operator norms $\|C_t\|_{\rm op}\le1$. Take a common orthogonal left map $L$, orthogonal right maps $R_t$ and common $G\in GL(k)$. Require entries of $LAG,G^{-1}B_tR_t^\top$ in $[-1,1]$. Use adjacent mean-preserving rounding to $\{-1,0,1\}$ with one shared weight decode $U$ and private inputs $V_t$. Impose $\mathbb E UV_t=T_t=LC_tR_t^\top$. The loss is $D_t=\mathbb E\|UV_t-T_t\|_F^2$. All transforms are fixed before rounding and supplied free. The scalar format costs $2k(m+n_1+n_2)$ bits. No claim is made about charging the transforms.

Put $S_t=\operatorname{im} C_t$, $H_t=C_tC_t^\top$, $s_t$ equal to the smallest positive singular value of $C_t$ and
$$
 N_t=\|C_t\|_*-\|C_t\|_F^2,\qquad E_t=(D_t-N_t)/s_t .
$$
Write $p_i=\min(\alpha_i,\pi/2-\alpha_i)$ for the positive folded principal angles of $S_1,S_2$, omitting zeros. For sharpness, assume the associated mutually orthogonal principal planes reduce both Grams, each restriction is $s_t^2 u_tu_t^\top$ along its task's principal unit vector, and the Grams commute on the remaining space. In particular these conditions hold for scaled partial isometries of arbitrary ranks and widths. Only attainment uses these extra hypotheses.

Use
$$
 \ell=\pi/4,\quad f(x)=\cos x+\sin x-1\quad(0\le x\le\ell),
 \quad d=f(\ell)=\sqrt2-1,\qquad
 I(w)=f^{-1}(w)=\ell-\arccos((1+w)/\sqrt2).
$$
The function $f$ is increasing and concave. Its increasing convex inverse on $[0,d]$ satisfies $I(u)+I(v)\le I(u+v)$ for nonnegative costs with $u+v\le d$.

## Budget formula

Let $F=\sum_i f(p_i)$ and $B=(b-N_2)/s_2$ for the task 2 budget $D_2\le b$. Negative $B$ is infeasible. For $B\ge F$ the optimum is $N_1$. In between, write the optimum as $N_1+s_1 M(B)$.

For two positive angles $q\le p$, the entire formula is
$$
\boxed{ M(B)=
\begin{cases}
 f(p)+f(q-I(B)) & 0\le B\le f(q),\\[2pt]
 \min\{f(p-I(B-f(q))),\ f(q)+f(p-I(B))\}
     & f(q)\le B\le f(p),\\[2pt]
 f(q-I(B-f(p))) & f(p)\le B\le F .
\end{cases}}
$$
This includes equal folds and complementary principal angles. For any nonempty list, put $q=\min_i p_i$. The two outer intervals admit the same solution
$$
 M(B)=
 \begin{cases}
 F-f(q)+f(q-I(B)) & 0\le B\le f(q),\\
 f(q-I(B-F+f(q))) & F-f(q)\le B\le F .
 \end{cases}
$$
For a single angle the two descriptions coincide. For an empty list the assumptions give simultaneous floors.

To attain the formulas, choose $x_i\in[0,p_i]$ with $E_2=\sum_i f(x_i)$ and $E_1=\sum_i f(p_i-x_i)$ by (2) of the pinned note. The outer intervals split a smallest plane after assigning all others to one task. In the middle interval, either take $x_q=q,x_p=I(B-f(q))$ or take $x_q=0,x_p=I(B)$. Use the cheaper option. The construction places the common axes along a shortest arc modulo $\pi/2$ in each principal plane. Common eigenvectors serve on the remainder. Extending the active axes first through $\operatorname{im} A$ permits the shared partial identity gauge, and private singular axes separate the columns.

## The outer intervals and the limitation of clipping

For any list $v$ of nonnegative angles at most $\ell$, write $J_c(v)=\sum_i\min(c,v_i)$ and let $T_k(v)$ be the sum after dropping the $k$ largest terms, zero beyond the list. Then
$$
 T_k(v)=\max_{0\le c\le\ell}(J_c(v)-kc),\qquad
 J_c(v)=\min_{k\ge0}(T_k(v)+kc).
$$
Both follow by cutting a sorted list at the threshold. The pinned bound gives lists $v_1,v_2$ with $\sum_j f(v_{tj})\le E_t$ and $J_c(v_1)+J_c(v_2)\ge J_c((p_i))$ for every $c$.

If $E_2\le B\le f(q)$, then $\sum_j v_{2j}\le I(B)=x$. Therefore $T_k(v_1)\ge T_k((p_i))-x$ for all $k$. By nonnegativity these tails dominate those of the list obtained by shortening a smallest angle by $x$. The second identity transfers dominance back to all clips. Integration against $-f''(c)\,dc$ gives the first outer bound, since $f(0)=f'(\ell)=0$. Interchange the tasks and invert that decreasing bound for the last interval.

The middle interval needs more information. For $p=\arctan(3/4),q=\arctan(9/40)$ take $v_1=v_2=(\arctan(36/77))$. Both lists together satisfy every clip because twice their common angle exceeds $p+q$. Each costs $28/85$, less than both the budget $1172/3485$ and its optimum $6/17$ proved below. Zero padding and unit column weights also satisfy the stronger clipped relaxation with the polar column weights in the pinned note. These lists are a witness to the relaxation's gap, with no claim that a pair of frames realizes them.

## A geometric estimate below the one-angle maximum cost

For equal-dimensional subspaces write $\operatorname{dist}(S,S')$ for the sum of the ordinary, unfolded principal angles. We will use a direct consequence of the pinned angular motion proof. For any piecewise linear 1-Lipschitz $h$ on $[0,\ell]$ with $h(0)=0$, the sum of $h$ on the folded principal angles of two subspaces changes by at most $\operatorname{dist}(S,S')$ when one subspace moves from $S$ to $S'$. Indeed, in the pinned proof replace the clipped angle function of $\lambda$ by
$$
 h(\min\{a,\pi/2-a\}),\qquad a=\arcsin\sqrt\lambda .
$$
Its slopes in $a$ have absolute value at most one. Approximating the slopes in integral norm by continuous slopes of that bound, vanishing near both endpoints, gives the same trace derivative estimate $2\sqrt{\lambda(1-\lambda)}\,|h_{\rm smooth}'(\lambda)|\le1$. The trace derivative along the matched principal-vector path is thus bounded by the nuclear norm of the moving frame's derivative, and integration proves the assertion. Successive moves add their bounds. Below, saying a subspace can be moved at cost $z$ means there is such a sequence with sum of distances at most $z$.

**Single-task estimate.** Let $M$ have rank $r>0$ and all nonzero singular values at least one. Suppose
$$
 \|M\|_{1,e}-\|M\|_*\le E<d,\qquad t(E)=I(E/2),
$$
where $\|M\|_{1,e}$ is the sum of the absolute entries. Its image admits at least one of these descriptions.

1. It can be moved to a coordinate $r$-space at cost at most $2t(E)$.
2. It can be moved at cost at most $\delta$ to a coordinate $r$-space with one axis rotated toward an outside coordinate by $\alpha$. Here
$$
 0\le\delta\le t(E)\le\alpha<\ell,\qquad
 f(\alpha)+f(\delta)=E .
$$

In particular a move to coordinate axes always costs at most $I(E)$. To apply this to a task use $M=T_t/s_t$. An integer output entry $Z$ satisfies $\mathbb E Z^2\ge |\mathbb E Z|$. Product unbiasedness thus gives $D_t\ge\|T_t\|_{1,e}-\|C_t\|_F^2$, or $\|M\|_{1,e}-\|M\|_*\le E_t$.

### Selecting independent columns

Let $Y$ be the polar partial isometry of $M$, obtained by setting the nonzero singular values to one. For corresponding columns $x,y$ put $Q=\|y\|_2^2$, $H=\langle x,y\rangle\ge Q$, $\Delta=\|x\|_1-H\ge0$. Then $\sum Q=r$, $0\le Q\le1$, $\sum\Delta\le E$. For $Q>0$ let $\rho(x)=\|x\|_1/\|x\|_2$. Cauchy gives
$$
 \Delta\ge H(\rho(x)/\sqrt Q-1)\ge\sqrt Q\,\rho(x)-Q .
$$
A column with $Q\le1/2$ costs at least $d Q$, including $Q=0$. Hence there are at least $r$ columns with $Q>1/2$, else the remaining $Q$ values sum to at least one.

For any such column, $\sqrt{2Q}-Q\ge d$ implies $\rho(x)<\sqrt2$ and $H/\|x\|_1=H/(H+\Delta)>Q/(Q+d)\ge\sqrt{Q/2}$. There is a unique pivot $i$ with $|x_i|>\sum_{j\ne i}|x_j|$ by $\|x\|_2^2\le\|x\|_\infty\|x\|_1$. Write $b=|y_i|$, $e=\sqrt{Q-b^2}$. If $b\le e$, then $H/\|x\|_1\le(b+e)/2\le\sqrt{Q/2}$, impossible. Thus $H/\|x\|_1\le b$ and $\Delta\ge Q(1/b-1)$. Two selected columns with the same pivot have $b_1^2+b_2^2\le1$ since $YY^\top$ is a projection. They would cost at least
$$
 \tfrac12(1/b_1+1/b_2-2)\ge\sqrt2-1
$$
by convexity of the reciprocal and $b_1+b_2\le\sqrt2$. Thus all pivots differ. The pivot block after scaling its diagonal to one is strictly column diagonally dominant, so the selected columns are independent and number exactly $r$.

For each selected column scale its pivot to one and let $w_j$ be the sum of the remaining absolute entries, $\theta_j=\arctan w_j<\ell$. Then
$$
 f(\theta_j)\le\rho(x_j)-1\le\Delta_j .
$$
The first inequality uses the Euclidean norm bound $\sqrt{1+w_j^2}$ on the scaled column. The second uses $\sqrt Q\rho-Q-(\rho-1)=(1-\sqrt Q)(1+\sqrt Q-\rho)\ge0$.

### The graph over the pivots

Reorder rows so the scaled selected columns read $\binom{A_0}{B_0}$ with $A_0$ the pivot block. Their span is the graph of $Z=B_0 A_0^{-1}$. Write $Z_j$ for its columns and $a_j$ for the off-diagonal absolute sum of column $j$ of $A_0$. If $K=\max_j\|Z_j\|_1$, then $ZA_0=B_0$ gives
$$
 \|Z_j\|_1\le w_j-a_j+a_j K .
$$
At a maximizing column this implies $K<1$, so $\|Z_j\|_1\le w_j$ for each $j$.

We can replace any subset of the graph vectors $e_j+Z_j$ one at a time by their coordinate vectors $e_j$ at total cost at most the sum of their $\theta_j$. In one step the remaining vectors span a space perpendicular to $e_j$. Projecting off that space leaves $e_j$ plus a perpendicular vector of norm at most $\|Z_j\|_2$. The sole changing angle is at most $\arctan\|Z_j\|_2\le\theta_j$.

If all selected $\Delta_j\le E/2$, then $\sum_j\theta_j\le2t(E)$ by convexity of $I$ on $[0,E/2]$ and the cost sum. This gives description 1, also when $E=0$.

Otherwise there is one selected $j$ with $\Delta_j>E/2$. For $i\ne j$, $\|Z_i\|_1\le\tan\theta_i<1/4$ since $f(\arctan(1/4))>d/2$. We claim
$$
 \rho(e_j+Z_j)\le\rho(x_j).
$$
Write the scaled column as $(e_j+a,b)$ with the pivot component of $a$ zero. Set $A=\|a\|_1$, $B=\|b\|_1$, $r_0=\|b\|_2$, $T=1+A+B<2$. Then $\|Z_j-b\|_1\le A/4$. Define $U=\sqrt{1+r_0^2+A^2}$ and $V=\sqrt{1+(r_0-A/4)_+^2}$. The desired comparison follows from
$$
 \rho(e_j+Z_j)\le (T-3A/4)/V\le T/U\le\rho(x_j).
$$
Indeed $T(U^2-V^2)\le2A^2+A r_0\le A(1+A)\le(3A/4)(2+A^2)\le(3A/4)U(U+V)$, proving the middle step.

### Approximating one unit vector by a coordinate-plane rotation

Normalize $e_j+Z_j$ to a unit vector $v$ and write $D=\|v\|_1-1\le\Delta_j<d$. Denote its angle to the pivot by $\theta<\ell$. Either $\theta\le2t(D)$ or we show that $v$ is within angle $\eta\le\alpha$ of an axis rotated by $\alpha$ in a single coordinate plane, with
$$
 f(\alpha)+f(\eta)\le D.
$$
Assume $\theta>2t(D)$. Write $v=\cos\theta\, e_j+\sin\theta\,u$ with unit tail $u$. If $\omega$ is the angle of $u$ to its closest signed coordinate, put $H=\|u\|_1-1$. We have
$$
 H=(D-f(\theta))/\sin\theta
 <\min\left\{\tan(\theta/4)(1+\tan(\theta/2)),
               \frac{d-f(\theta)}{\sin\theta}\right\}.
$$
The first expression is $(2f(\theta/2)-f(\theta))/\sin\theta$ by half angles. For $\theta\le\theta_0=\arctan(1/2)$ it is less than $5/32$ since $\tan(\theta_0/2)=\sqrt5-2<1/4$. For $\theta\ge\theta_0$ the second is at most $\sqrt{10}-3<1/6$. Thus $H<1/6$, which forces $\omega<\ell$ by $\|u\|_1\ge1/\|u\|_\infty$. Hence $H\ge f(\omega)$ by the length of the residual tail. On $[0,3/16]$,
$$
 f(x)\ge x-x^2/2-x^3/6\ge 9x/10.
$$
It follows that $\omega<3/16$ because $f(3/16)>1/6$.

Write $g=f'(\theta)$. We need $g^2\ge\omega(1+\omega/3)$. For $\theta\le\theta_0$ this follows from $g^2\ge1/5>51/256$. Otherwise
$$
 g^2=(d-f(\theta))(\sqrt2+1+f(\theta))
 >\frac{\sqrt{10}+3}{5}H\ge\frac{27}{25}\omega\ge \omega(1+\omega/3).
$$
Here $D<d$, $\sin\theta\ge1/\sqrt5$ and $1+f(\theta)\ge3/\sqrt5$. These estimates give $H\ge\omega(1-g^2/2)$.

Put $z=\omega\sin\theta$, $\alpha=\theta-zg$ and $\eta=z\sqrt{1+g^2}$. Since $z\le3\theta/16$ and $0\le g\le1$, we have $0\le\eta\le\alpha\le\theta$. Rotate the pivot by $\alpha$ toward the closest signed tail coordinate. The angle from the new axis to $v$ is at most $\eta$. Indeed, interpolate the polar angle linearly from $\theta$ to $\alpha$ while moving the tail direction along its arc of length $\omega$ at constant speed over unit time. The squared speed is at most $(zg)^2+\sin^2\theta\,\omega^2$. Concavity of $f$ now yields
$$
 f(\alpha)+f(\eta)\le f(\theta)-zg^2+z(1+g^2/2)
 =f(\theta)+z(1-g^2/2)\le D .
$$

To finish the single-task estimate, first move every graph vector other than $j$ to its coordinate axis. These costs have angle bounds $\theta_i$ with $f(\theta_i)\le E/2$. For $j$ add either two bounds $t(D),t(D)$ when $\theta\le2t(D)$ or the pair $\alpha,\eta$ just obtained. The sum of $f$ of all bounds is at most $E$. When every bound costs at most $E/2$, the sum of bounds is at most $2t(E)$ by convexity of $I$ on $[0,E/2]$. In the second alternative we may rotate the chosen axis back by $\alpha$ for this conclusion. Otherwise only $\alpha$ can cost more than $E/2$. Leave that rotation in place. The other bounds sum to at most $\delta=I(E-f(\alpha))$ by convexity. This proves description 2.

## Why two rotations suffice for the converse

Consider the remaining open interval $f(q)< B < f(p)$ with $q<p$. Any policy costing at least $f(p)$ on task 1 already satisfies the asserted bound. Otherwise the outer interval results in both orders imply
$$
 f(q)<E_1,E_2<f(p)\le d .
$$
Set $E_- =\min(E_1,E_2)$ and $E_+=\max(E_1,E_2)$. We will show
$$
 p\le I(E_+)+I(E_--f(q)). \tag{3}
$$
In either order of the costs this implies the middle-interval minimum by $E_2\le B$. In fact $I(E)-I(E-f(q))$ is increasing in $E$ by convexity, so the right side of (3) is the larger of the two expressions obtained by subtracting $f(q)$ from one cost before taking its inverse.

Define
$$
 s(E,x)=I(E)-x-I(E-f(x)),\qquad 0\le x\le I(E),\quad E<d.
$$
This is the reduction in total angle when the same cost is split between two angles. It is nonnegative by convexity of $I$, vanishes at zero, and is increasing in $E$ at fixed $x$ by the same convexity. It is concave in $x$, since $I$ is increasing convex and $E-f(x)$ is convex. Its maximum occurs at $t(E)$, since there $I(E-f(x))=x$ and the derivative of $s$ in $x$ vanishes. Also $s(E,x)=s(E,I(E-f(x)))$.

Apply the single-task estimate on both sides. Coordinate subspaces have only zero folded angles. Using $h(x)=x$ in the motion bound, if either task $i$ has description 1, then
$$
 p+q\le I(E_1)+I(E_2)-s(E_i,t(E_i))
 \le I(E_1)+I(E_2)-s(E_-,q).
$$
This is (3). Suppose then that both tasks have description 2 with rotations $\alpha_i$ and bounds $\delta_i$. Set $R=\delta_1+\delta_2$. Moving each side to coordinate axes via its rotation gives
$$
 p+q\le I(E_1)+I(E_2)-s(E_1,\delta_1)-s(E_2,\delta_2).
$$

If $q\le R$, split $\min\{q,I(E_--f(q))\}$ as $z_1+z_2$ with $0\le z_i\le\delta_i$. The sum is at most $t(E_-)$. Since $s(E_i,x)$ increases up to $t(E_i)$ and $\delta_i\le t(E_i)$,
$$
 \sum_i s(E_i,\delta_i)\ge\sum_i s(E_-,z_i)\ge
 s(E_-,z_1+z_2)=s(E_-,q).
$$
The second comparison uses concavity and the zero at the origin. This again gives (3).

It remains to consider $q>R$. Stop each move at its rotated coordinate space. Those two spaces must have at least two positive folded angles, since otherwise $h(x)=\min(q,x)$ gives $2q\le q+R$. If their coordinate planes overlap in a coordinate axis, both spaces split into ordinary coordinate directions outside at most three axes and subspaces inside those three. Two subspaces inside three dimensions have at most one nontrivial angle. Thus the rotations act on disjoint pairs of coordinates. Each pair contributes at most one nonzero folded angle, equal to the angle of its rotation when nonzero, so the stopped pair has exactly the two folds $\alpha_i$.

Order them as $\alpha_i\ge\alpha_j=\beta$. We have
$$
 p+|q-\beta|\le\alpha_i+R .
$$
For $q\ge\beta$ use $h(x)=x$. For $q<\beta$ take $h(x)=|x-\beta|-\beta$. Then $h(q)=-q$, $h(p)\ge p-2\beta$ and $h(\alpha_i)+h(\beta)=\alpha_i-3\beta$, which gives the inequality.

Now $\alpha_i+\delta_i\le I(E_i)$ and
$$
 \delta_j-|q-\beta|\le I(E_j-f(q)).
$$
The latter is immediate when $q\le\beta$ or the left side is nonpositive. Otherwise $q>\beta\ge\delta_j$ and $x=\beta+\delta_j-q>0$. The pair $(q,x)$ has the same total as $(\beta,\delta_j)$ with a larger maximum. Concavity gives $f(q)+f(x)\le f(\beta)+f(\delta_j)=E_j$. Therefore $p\le I(E_i)+I(E_j-f(q))$, which implies (3). This proves the formula throughout the middle interval against arbitrary private right axes, larger ambient spaces and all allowed couplings.

## An exact example and a boundary

Take $A=I_4$, $p=\arctan(3/4)$ and $q=\arctan(9/40)$. Write $x=\arctan(13/84)$ so that $p-x=\arctan(8/15)$. The following columns already have the desired common axes
$$
 B_1=\begin{pmatrix}15/17&0\\8/17&0\\0&1\\0&0\end{pmatrix},\qquad
 B_2=\begin{pmatrix}84/85&0\\-13/85&0\\0&40/41\\0&-9/41\end{pmatrix}.
$$
Both products have orthonormal columns. Their cross matrix has diagonal $4/5,40/41$, so the two principal angles are $p,q$. The shared rounded weight is the identity. At $B=8/41+12/85=1172/3485$ task 2 pays the smaller plane in full and rotates by $x$ in the other. Task 1 pays $f(p-x)=6/17$. Because this exceeds $B$, the other choice of whole plane cannot lower it. In detail, $I(6/17)+I(B-f(q))=p$ and convexity of $I$ gives $I(B)+I(6/17-f(q))\le p$. Thus the first middle branch is optimal. The clipped example above misses this obstruction.

The shortening in the vector estimate matters. Write $a=\arctan(5/12)$ and $b=\arctan(100/2499)$. Take $v=(\cos b\cos a,\cos b\sin a,\sin b)$. Simply rotating by $a$ leaves distance $b$, giving $f(a)+f(b)=11278/32513$ while $D=11270/32513$. The vector's pivot angle exceeds $2t(D)$. Rotating instead by $a-\arctan(400/39999)$ leaves distance at most $\arctan(96/2303)$ and the combined cost bound drops below $D$. The replay checks the inequalities exactly.

More generally the linear bound $E_1+E_2\ge F$ is exact at every budget that is a subset sum of the $f(p_i)$, since one may allocate exactly those whole planes to task 2. Between such budgets the minimum within the plane family always has at most one split, even for many unequal angles. In the cost variables $y_i=f(x_i)$ each term $f(p_i-I(y_i))$ is concave on $[0,f(p_i)]$. At a fixed sum of the $y_i$, varying two interior entries until one reaches an endpoint cannot increase the objective in at least one direction. Iteration proves the claim within the family.

The proof of optimality among all axes uses $E_t<d$ in the middle interval and the fact that two rotations on overlapping pairs can produce at most one nonzero fold. For three or more unequal positive folds, this note leaves the remaining budgets between the outer intervals open except for the subset sums and previously known special cases. A natural next question is whether several large, nearly disjoint coordinate rotations can be selected under a higher total excess. The result does not address clipped coefficients, biased products, a finite charge for arbitrary real axes or nearest-grid reachability with fixed axes.

## Replay

Run `python3 -B check_unequal_planes.py` beside this note and compare to `check_unequal_planes.txt`. The script uses standard-library rational arithmetic, exact integration of a shared uniform draw and algebraic sign tests. It checks the construction, both outer intervals, both middle choices, a complementary principal angle, the gap in the clipped relaxation and scalar constants used in the estimates. Finite checks illustrate the proof. They do not establish the universal geometric comparisons.
