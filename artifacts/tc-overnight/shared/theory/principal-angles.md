# A principal-angle bound and sharp high-rank budget laws

This note concerns the product-unbiased, free-axis model of `nuclear-axes.md` (SHA-256 `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f`). It gives a lower bound for arbitrary dimensions, an exact deterministic budget law for a class of high-rank pairs, and an exact randomized law for a larger class. The argument compares the images of the products directly. The separate `compression-obstruction.md` explains why putting all embedded vectors on fewer axes cannot be a general proof.

## Assumptions and results

Let $A\in\mathbb R^{m\times k}$, $B_t\in\mathbb R^{k\times n_t}$, $C_t=AB_t$, $\|C_t\|_{\mathrm{op}}\le1$ for $t=1,2$. Choose common orthogonal left axes $L$, private right axes $R_t$, and $G\in GL(k)$, with all entries of $LAG$ and $G^{-1}B_tR_t^\top$ in $[-1,1]$. Use adjacent mean-preserving rounding to $\{-1,0,1\}$, with the same decoded weight matrix $U$ for both input decodes $V_t$, and require
$\mathbb E UV_t=T_t=LC_tR_t^\top$.
The losses are $D_t=\mathbb E\|UV_t-T_t\|_F^2$. The fixed scalar format costs $2k(m+n_1+n_2)$ bits. All axes are free side information. The deterministic law fixes axes before random rounding. The randomized law imposes the hypotheses conditional on the axes and uses one mode bit to choose between two supplied sets of axes.

Set $H_t=C_tC_t^\top$, $S_t=\operatorname{im} C_t$, $r_t=\dim S_t$, $s_t$ the least positive singular value, and $N_t=\|C_t\|_*-\|C_t\|_F^2$. If either product is zero, the separate minima $N_1,N_2$ are simultaneous. Otherwise put
$$
 \ell=\pi/4,\qquad f(x)=\cos x+\sin x-1\quad(0\le x\le\ell),\qquad d=f(\ell)=\sqrt2-1.
$$
For the principal angles $\alpha_i$ of $S_1,S_2$, write $\phi_i=\min(\alpha_i,\pi/2-\alpha_i)$ and discard zeros. Define $F=\sum_i f(\phi_i)$.

**General lower bound.** Every policy satisfies $D_t\ge N_t$ and
$$
 \boxed{\frac{D_1-N_1}{s_1}+\frac{D_2-N_2}{s_2}\ge F.}
$$
The deterministic bound is stronger. For each task there are angles $\beta_{tj}\in[0,\ell]$, one per column of $T_t$, satisfying
$$
 \frac{D_t-N_t}{s_t}\ge\sum_j f(\beta_{tj}),
 \qquad
 \sum_i\min(c,\phi_i)\le\sum_{t,j}\min(c,\beta_{tj})\quad(0\le c\le\ell).
 \tag{1}
$$

**When the bounds are sharp.** Assume an orthogonal decomposition into the principal planes of the nontrivial angles and a remainder. On each plane $H_t=s_t^2 u_tu_t^\top$ for its unit principal direction $u_t$. These planes reduce both Grams, and the Grams commute on the remainder. This holds in particular for scaled partial isometries of arbitrary ranks and widths, since $H_t=s_t^2 P_{S_t}$ in that case. It allows unrelated larger singular values on the commuting remainder.

A budget $D_2\le b$ is infeasible exactly for $b<N_2$, even without the sharpness assumptions. Under those assumptions the randomized optimum at every feasible budget is
$$
 \boxed{D_1^{\mathrm{rand}}(b)=N_1+s_1\max\{0,F-(b-N_2)/s_2\}.}
$$

For deterministic axes suppose in addition that all $h$ nonzero folded angles equal $p$. This permits both angles $p$ and $\pi/2-p$. If $h=0$, the two floors are simultaneous. Otherwise put
$$
 A_p(z)=j f(p)+ f(z-jp),\qquad j=\lfloor z/p\rfloor,\qquad 0\le z\le hp.
$$
The function is continuous and strictly increasing. The deterministic optimum at every feasible budget is
$$
 \boxed{
 z=A_p^{-1}\big(\min\{h f(p),(b-N_2)/s_2\}\big),
 \qquad D_1^{\mathrm{det}}(b)=N_1+s_1 A_p(hp-z).
 }
$$
One may trade a whole plane at a time. At most one plane needs an intermediate angle. Each inverse uses one scalar branch of $f^{-1}(w)=\ell-\arccos((1+w)/\sqrt2)$.

## Integer bound and attainability

For an integer random variable of mean $a$, its second moment is at least its mean absolute value and therefore at least $|a|$. Thus
$$
 D_t\ge \|T_t\|_{1,e}-\|C_t\|_F^2\ge N_t,
 \qquad \|M\|_{1,e}=\sum_{ij}|M_{ij}|.
$$
The second inequality follows by summing the nuclear norms of the one-entry summands. Whenever $L$ maps $\operatorname{im}A$ to initial coordinate axes, the entrywise lower bounds are simultaneously attainable. Take the first $\operatorname{rank}A$ columns of $G$ to lift those axes through $LA$ and complete by a large finite common multiple of a basis of $\ker A$. Applying $LA$ proves independence of these columns. The rounded weight is the deterministic partial identity, and the active input rows are the corresponding rows of $T_t$, in range by the operator norm bound. Increasing the common multiple makes all kernel rows of both inputs in range without changing the active ones. Adjacent input rounding gives equality. Choosing singular axes of task 2 and extending first through $\operatorname{im}A$ proves feasibility for every $b\ge N_2$.

The usual principal planes can be obtained by singular bases of the cross-product of orthonormal frames of $S_1,S_2$. Matched unit vectors have inner products $\cos\alpha_i$, and vectors in different pairs are mutually orthogonal. Equal and perpendicular pairs and all unmatched directions form the commuting part of the two range projections. In each nontrivial principal plane choose left axes on a shortest arc between the two preferred line pairs, measured modulo $\pi/2$. Choose distances $p_i-x_i,x_i$ to the respective pairs, where $p_i=\phi_i$ and $0\le x_i\le p_i$. On the remainder take common eigenvectors, placing all active directions first, then extending through $\operatorname{im} A$ before its orthogonal complement. Private right axes put each task's orthogonal singular directions in separate columns. This gives
$$
 D_1=N_1+s_1\sum_i f(p_i-x_i),\qquad D_2=N_2+s_2\sum_i f(x_i).
 \tag{2}
$$
In particular $x_i=0$ for all $i$ and $x_i=p_i$ for all $i$ give the two ends of the randomized segment. Put probability $\min(1,(b-N_2)/(s_2 F))$ on the second endpoint when $F>0$. When $F=0$ the floors already coincide in a single policy.

For the converse, (1) implies the general bound by integrating in $c$ against $-f''(c)\,dc$ since $f(x)=\int_0^\ell\min(c,x)(-f''(c))\,dc$ and $f'(\ell)=0$. Conditional expectation preserves the linear inequality. If every $p_i=p$, set $z_t=\sum_j\min(p,\beta_{tj})$. Then $z_1+z_2\ge hp$. Any list of angles in $[0,p]$ summing to $w\le hp$ has total $f$-cost at least $A_p(w)$. Indeed, shifting mass between any two interior terms until one hits an endpoint can only decrease the sum in at least one direction by concavity. For larger totals discard the surplus first. Hence one may choose $z\in[0,hp]$ with $z\le z_2$, $hp-z\le z_1$ and lower-bound the costs by $A_p(z),A_p(hp-z)$ respectively. Taking $j$ angles $x_i=p$, one equal to the remainder if positive and all others zero in (2) gives equality for both tasks. This proves the budget inversion once (1) is established.

## Angular change under subspace motion

For subspaces $S,T$ put $J_c(S,T)=\sum_i \min(c,\alpha_i,\pi/2-\alpha_i)$. In an orthonormal frame $W$ of $S$ this is the trace of $h_c(W^\top P_T W)$ where
$$
 h_c(\lambda)=\min(c,\arcsin\sqrt\lambda,\arccos\sqrt\lambda).
$$
Extra zero eigenvalues do not contribute. This expression is symmetric in $S,T$ by the singular values of their cross-frame matrix.

* Deleting one dimension from $S$ changes $J_c$ by at most $c$. Indeed $J_c$ is the integral for $0<u<c$ of the number of eigenvalues in $(\sin^2 u,\cos^2 u)$. A codimension-one compression interlaces the eigenvalues by the variational principle. The count in an interval changes by at most one, as each upper-tail count drops by zero or one.
* Rotating $S$ to a space of the same dimension with principal angles $\delta_i$ changes $J_c$ by at most $\sum_i\delta_i$. To see this, rotate the matched principal vectors through their mutually orthogonal planes at constant speeds over time $[0,1]$. The moving frame $W$ satisfies $W^\top W'=0$ and $\|W'\|_*=\sum_i\delta_i$.

Here are details of the second assertion, including eigenvalue coincidences. First replace $h_c$ by any $C^1$ function $h$ on $[0,1]$ with $2\sqrt{\lambda(1-\lambda)}|h'(\lambda)|\le1$. For $K=W^\top P_T W$ the derivative of $\operatorname{tr} h(K)$ is $\operatorname{tr} h'(K)K'$. This follows for polynomials by cyclicity and in integrated form for $C^1$ functions by uniformly approximating $h'$ by polynomials and integrating. For orthonormal eigenvectors $v_i$ of $K$, write
$$
 w_i=P_T Wv_i-\lambda_i Wv_i.
$$
These vectors are mutually orthogonal, perpendicular to $W$ and have lengths $\sqrt{\lambda_i(1-\lambda_i)}$. The derivative is $\sum_i2 h'(\lambda_i) w_i^\top W'v_i$. Its magnitude is at most $\|W'\|_*$, since $\sum_i2h'(\lambda_i)w_iv_i^\top$ has operator norm at most one. Integrate and pass to $h_c$ by uniform approximation. Explicitly, in the variable $a=\arcsin\sqrt\lambda$ the function is piecewise linear with slopes of magnitude at most one. Approximate these slopes in integral norm by continuous slopes bounded by one, zero on small neighborhoods of both endpoints. Integration gives uniform convergence and the required derivative bound after substitution.

As a consequence, if deleting $r_t-k_t$ dimensions of $LS_t$ leaves a subspace at principal angles $\delta_{ti}$ from a coordinate $k_t$-space, then
$$
 \sum_i\min(c,\phi_i)\le
 \sum_t\big(c(r_t-k_t)+\sum_i\delta_{ti}\big).
 \tag{3}
$$
Indeed $J_c$ vanishes for two coordinate spaces. The changes may be made successively for the two tasks.

## Extracting coordinate directions from one matrix

Suppress the task subscript. Let $M=T/s$ and $Y$ be its polar partial isometry. In a thin singular decomposition $M=U_0\Sigma V_0^\top$ take $Y=U_0V_0^\top$, so $YY^\top$ is a rank-$r$ projection and every diagonal entry of $\Sigma$ is at least one. For corresponding columns $x,y$ of $M,Y$, put
$$
 q=\|y\|_2^2,\qquad \Delta=\|x\|_1-\langle x,y\rangle,\qquad
 \beta=f^{-1}(\min\{\Delta,d\}).
$$
We have $0\le q\le1$, $\langle x,y\rangle\ge q$, $\Delta\ge0$, $\sum q=r$ and $\sum \Delta=\|M\|_{1,e}-\|M\|_*$. The integer lower bound proves the first part of (1).

Fix $0<c\le\ell$. Keep the columns with **positive** $cq-\beta$. Each such column has one row $i$ with $a=|x_i|>t=\sum_{k\ne i}|x_k|$. Write $\theta=\arctan(t/a)$. Group the kept columns by $i$. We will prove
$$
 \sum_{j\text{ in group }i}(c q_j-\beta_j)\le c-\min_{j\text{ in group }i}\theta_j .
 \tag{4}
$$

First see why this suffices. Take the minimizing column from each of the $k$ groups. Reorder rows and scale columns to make the selected $k\times k$ block $A_0$ have unit diagonal. With $B_0$ the other rows, the off-diagonal absolute sum of column $j$ in $A_0$, plus its absolute sum in $B_0$, equals $\tan\theta_j<1$. Thus $A_0$ is invertible by strict column diagonal dominance. The chosen span is the graph of $Z=B_0A_0^{-1}$ over the selected axes. From $ZA_0=B_0$, the largest column $\ell_1$ norm of $Z$ is at most one, for a larger maximum would contradict that equation at its maximizing column. Applying the same equation again gives $\|Z_{:,j}\|_1\le\tan\theta_j$. The graph has principal angles $\arctan\sigma_j(Z)$ from those axes by a singular decomposition, padded with zeros. Concavity of $u\mapsto\arctan\sqrt{u}$ and the diagonal of $Z^\top Z$ give
$$
 \sum_i \delta_i=\sum_i\arctan\sigma_i(Z)
 \le\sum_j\arctan\|Z_{:,j}\|_2\le\sum_j \theta_j .
$$
Indeed each diagonal entry is an average of the eigenvalues with squared orthogonal entries as weights, which also sum to one down columns. The selected span belongs to $\operatorname{im} M$ so it can be reached by deleting $r-k$ dimensions. The empty selection has cost $cr$. In all cases (4) yields
$$
 c(r-k)+\sum_i\delta_i
 \le cr-\sum_{j\ \mathrm{kept}}(cq_j-\beta_j)
 =\sum_j\min(cq_j,\beta_j)\le\sum_j\min(c,\beta_j).
$$
Apply (3) to obtain (1). In fact the stronger middle expression also follows.

### Which columns can be kept?

For a kept column $q>0$ and $\Delta=f(\beta)<f(cq)$. We have
$$
 \Delta\ge q\left(\frac{\|x\|_1}{\langle x,y\rangle}-1\right).
 \tag{5}
$$
If $\|x\|_1\ge\sqrt2\|x\|_2$, the right side is at least $\sqrt{2q}-q$. This is at least $q$ for $q\le1/2$ and at least $d$ for $q\ge1/2$, impossible. Thus $\|x\|_1<\sqrt2\|x\|_2$. Since $\|x\|_2^2\le\|x\|_\infty\|x\|_1$, a unique pivot satisfies $a>t$ as asserted.

Put $b=|y_i|$, $e=\sqrt{q-b^2}$ and $u=\sqrt q$. Then
$$
 \frac{\langle x,y\rangle}{\|x\|_1}
 \le \frac{b+e\tan\theta}{1+\tan\theta}.
 \tag{6}
$$
If $b\le e$, this is at most $(b+e)/2\le u/\sqrt2$, again impossible. So $b>e$ and (6) is at most $b$. In particular $\Delta/q\ge 1/b-1$. Since $\Delta/q<\ell$, one has $b>1/2$, hence $q>1/4$. Using $f''\le-1$,
$$
 1/b-1 < f(\ell q)/q\le\ell-\ell^2 q/2
 <\ell-\ell^2/8 <\sqrt3-1.
$$
The last inequality follows from $\ell<4/5$. Thus $b>1/\sqrt3$. Each row of $Y$ has squared norm at most one, so at most two kept columns share a pivot.

Also $\|x\|_1/\|x\|_2\ge 1+f(\theta)$ by $\|x\|_2\le\sqrt{a^2+t^2}$. From (5)
$$
 \Delta\ge u(1+f(\theta))-u^2
     = f(\theta)+(1-u)(u-f(\theta))\ge f(\theta),
$$
as $u>1/2>d$. Consequently $\beta\ge\theta$. This proves (4) for a single column. For a pair with $q_1+q_2\le1$ the same conclusion suffices.

### Two kept columns sharing a pivot

Write $Q=q_1+q_2=1+v^2>1$ with $0<v\le1$, $\theta=\min(\theta_1,\theta_2)$ and $T_0=\ell v^2$. It suffices to show $\beta_1+\beta_2\ge\theta+T_0$. If $\theta\ge T_0$ this follows from $\beta_j\ge\theta$. Otherwise $z=\tan\theta\le v$ since $\arctan v\ge\ell v\ge\ell v^2$.

Let $w_j=(b_j+e_j z)/(1+z)$. By $b_j>e_j$ these are upper bounds in (6) for both columns. Put $B=b_1^2+b_2^2\le1$. Then
$$
 \|w\|_2\le\frac{\sqrt B+z\sqrt{Q-B}}{1+z}
 \le\frac{1+vz}{1+z}.
$$
Indeed the middle expression increases in $B\le1$ since $z\le v$. Hölder's inequality and (5) yield
$$
 \Delta_1+\Delta_2+Q\ge\sum_{j=1}^2 q_j/w_j
 \ge\frac{(q_1^{2/3}+q_2^{2/3})^{3/2}}{\|w\|_2}
 \ge K\frac{1+z}{1+vz},
 \qquad K=(1+v^{4/3})^{3/2}.
 \tag{7}
$$
The last step uses concavity of the $2/3$ power at fixed total $Q$ with both $q_j\le1$.

For clarity, we prove the scalar comparison
$$
 K\frac{1+\tan\theta}{1+v\tan\theta}-Q
 \ge 2 f((\theta+T_0)/2),\qquad 0\le\theta\le T_0.
 \tag{8}
$$
One has $K-Q\ge d v^2(3-v^2)$. In fact $k(x)=(1+x^{2/3})^{3/2}$ lies above the quadratic $1+x+d x(3-x)$ on $[0,1]$. Values match at zero and one and derivatives at one. The difference at an interior $x$ equals $k'''(\xi)x(x-1)^2/6$ for some $\xi\in(0,1)$ by applying Rolle's theorem three times after subtracting a suitable multiple of $x(x-1)^2$. Continuity at zero suffices. The sign follows from $k''(x)=-x^{-4/3}/(3\sqrt{1+x^{2/3}})$. Thus $K/Q\ge 1+d v^2$ and
$$
 \frac{K}{Q(1+v)}\ge\frac{1+d v^2}{1+v}\ge3/5>d/\ell
$$
by $2/5<d<9/20$ and $\ell>3/4$. The derivative of the left side of (8) with respect to $\theta$ is $K(1-v)/(\cos\theta+v\sin\theta)^2\ge (d/\ell)(1-v^2)$. Hence that side is at least
$d v^2(3-v^2)+(d/\ell)(1-v^2)\theta$.

Conversely $f(\ell x)\le d(2x-x^2)$ and $f'(\ell x)\ge1-x$ for $0\le x\le1$. The first follows from $f(\ell x)=d-2\sqrt2\sin^2(\ell(1-x)/2)$ and concavity of sine, the second from $f'(\ell x)=\sqrt2\sin(\ell(1-x))$. The tangent at $T_0$ gives
$$
 2f((\theta+T_0)/2)
 \le2f(T_0)-f'(T_0)(T_0-\theta)
 \le d v^2(3-v^2)+(d/\ell)(1-v^2)\theta .
$$
This proves (8). Since $2 f((\beta_1+\beta_2)/2)\ge f(\beta_1)+f(\beta_2)=\Delta_1+\Delta_2$ by concavity, (7) and (8) imply $\beta_1+\beta_2\ge\theta+T_0$. This completes (4) and the proof of (1).

## A two-plane calculation and where it stops

Take $A=I_4$, $C_1=[e_1,e_3]$ and $C_2=[(3e_1+4e_2)/5,(4e_3+3e_4)/5]$. Both singular lists are $(1,1)$ and both floors are zero. The principal angles are complementary, so both fold to $p=\arctan(3/4)$ with $f(p)=2/5$. For budget $b=2/5+4/13=46/65$, place one plane entirely at task 1's optimum and use $x=\arctan(5/12)$, with $f(x)=4/13$, in the other. This gives $\cos(p-x)=63/65$, $\sin(p-x)=16/65$ and deterministic optimum $14/65$. The randomized optimum is $4/5-46/65=6/65$, since the two endpoints cost $4/5$ on their nonpreferred task.

If the images coincide and the Grams do not commute, all folded angles vanish while simultaneous floors remain impossible. For example take $A=I_2$, $C_1=\operatorname{diag}(1,1/2)$ and rotate this matrix on the left by $\pi/4$ for $C_2$. Entrywise equality with the nuclear norm requires each support to contain at most one nonzero per row and column, since an operator-norm-one nuclear dual witness would need a signed unit entry at each nonzero. This would diagonalize both Grams in common axes. Here the two Grams do not commute. The plane formula of `nuclear-axes.md` resolves this example, whereas (1) only sees the common image.

For different nonzero folded angles under the sharpness assumptions, (2) is an attainable deterministic family and the randomized answer remains sharp. The general clipped inequalities alone have not been shown to characterize the full deterministic family. One follow-up is whether distinct principal planes can be mixed to improve on every choice in (2).

## Replay

Run `python3.11 -B verify.py` beside the two notes and compare with `verify.txt`. The script uses the standard library and seed 326541. Python 3.11.15 and 3.15.2 gave identical summaries. It checks 37 rational hyperplane bases, the four-row boundary example, the two-plane task means and losses by exact integration of a shared uniform draw, and 360 floating-point frame pairs with prescribed principal angles. It evaluates all breakpoints of the stronger clipped inequality including repeated endpoints, checks the grouped estimates including a deliberately chosen two-column case with $Q>1$ and $\theta<T_0$, and samples 10,201 scalar comparisons in (8). The group counts record singletons, pairs and pairs in that specific branch. These checks illustrate the arguments. The general claims depend on the proofs.
