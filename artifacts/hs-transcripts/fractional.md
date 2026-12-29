# Recovering a nearby fractional mask with a few nearly dependent constraints

[Alternating clipping](alternating.md) turns a small overshoot into a sharp sign mask when small submatrices of a flat transform have operator norm bounded away from one. Here a different solver can tolerate a polylogarithmic number of singular values **arbitrarily close to one, including equality** on each such submatrix. The starter has a different requirement. There must be a nearby point satisfying the input and output boxes together. No witness or exceptional singular vectors need be given. In the probe model a short public list of starters follows from a count bound alone.

## Assumptions and claim

Write $A$ for the supplied raw sign Hadamard and $H=A/\sqrt d$. For each nonzero bank vector use $u_i=x_i/\|x_i\|_2$. Omit zero vectors from the tests, keeping the original $m$ in the [peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Omit an empty problem. Set
$$
 T_{(i,p),j}=A_{pj}u_{ij},\qquad C=[T^\top,\ I_d].
$$

Assume forward and transpose products by $A$ on polynomially bounded integers cost $\widetilde O(d)$ each. On any requested coordinate set $J$ assume a [loose selector](clip.md#fast-rounding-from-a-loose-selector) of cost $\widetilde O(md)$ returning common signs for up to $2m$ inputs $f_i$ with
$$
        |A_{p,J}(f_{i,J}\odot s_J)|\le B\|f_{i,J}\|_2
$$
for known polylogarithmic $B\ge1$. The extra inputs are used only in rounding. For one flat input the single-input selector suffices. Charge access and preprocessing throughout. These are ordinary products and selections on the supplied table.

For integers $1\le k\le d$, $r\ge0$ and bounds $0<\gamma\le1\le S$, assume that for every set $D$ of at most $k$ columns of $C$,
$$
   C_{:,D}^\top C_{:,D}\preceq S I,\qquad
   \#\{\text{eigenvalues below }\gamma\text{ of this Gram matrix}\}\le r. \tag{1}
$$
Take $r,1/\gamma,S$ polylogarithmic. The upper bound need only hold on the specified sets. The global bound $\|C\|_{\rm op}^2=1+d\max_j\sum_i u_{ij}^2$ follows from column orthogonality, and can be as large as $1+md$. In particular, the restriction permits banks with more than polylogarithmically many inputs. It implies
$$
                \max_{ij}|u_{ij}|\le\sqrt{S/k}
$$
by taking $k$ output columns from any one input and testing at any coordinate.

In the single flat case absorb input signs into the mask so $T=H$ and take $S=2$. For output positions $I$ and input positions $J$, the Gram matrix is
$$
   \begin{pmatrix}I_{|I|}&H_{I,J}\\ H_{I,J}^\top&I_{|J|}\end{pmatrix}.
$$
Its eigenvalues are $1\pm\sigma_j(H_{I,J})$ and any additional ones. Thus (1) counts singular values **above** $1-\gamma$ for $|I|+|J|\le k$.

Let
$$
 \lambda=\sqrt{2\ln(4md)},\quad h=1/(100\lambda),\quad
 \delta=h^2/(1000 B^2 S),\quad b=\lambda-4h,\quad
 \mathcal K=\{w:\|w\|_\infty\le1,\ \|Tw\|_\infty\le b-h\}.
$$
We work at sufficiently large $d$ and $m\le d$ (for larger banks a [scan](../kh-sprint-2026-12-19/h1/scan.md) suffices). The bounds below count inner steps, trial centers, and points on a ray.
$$
 \begin{split}
 L&=\lceil\ln(8d)\rceil,\qquad \nu=\gamma/(100 S(r+1)),\\
 N&=\lceil10^4 SL/\nu\rceil,\qquad M=\lceil10^3(r+1)^2L\rceil,\qquad
 J_0=\lceil10L\rceil,\\
 P&=(r+1)(M+1)(J_0+1)(N+1),\qquad
 R=\delta\sqrt{k/(1000SP)}.
 \end{split}
$$
Assume $R\ge 10$.

**Claim.** Starting from any sign vector $s$ with $\operatorname{dist}_2(s,\mathcal K)\le R$, deterministic $\widetilde O(md)$ additional work obtains a common mask at peak $\lambda$ in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). The distance need never be computed. There is a capped run with a final product check, so other starters or tables can be tried safely.

In deterministic scalar probes on a known enumerable finite promise, log count $E=\widetilde O(k)$ of possible test systems up to signed permutations of the tests suffices to supply a list containing such a starter, with unrestricted computation. Thus one may take $k=d/\mathrm{polylog}(2d)$ and $E=\widetilde O(d)$ under (1). No arithmetic bound is claimed for this list construction.

## A nearby point in both boxes

For fixed $T$ let $X$ be fair signs and $f(X)=\operatorname{dist}_2(X,\mathcal K)$. The exponential tail for signed sums of coefficient norm one gives
$$
 \Pr[f(X)>0]\le2md\exp(-(\lambda-5h)^2/2)<0.6 .
$$
The distance to this nonempty closed convex set is convex and 1-Lipschitz. Its supporting affine form at each point gives $\sum_j(f-f^{(j)})_+^2\le4$, where the superscript flips one sign. Hence $\operatorname{Var} f\le2$ by summing the single-coordinate conditional variances (or expanding on the sign characters). Consequently $\mathbb E f\le\sqrt5$ since $\Pr[f=0]\ge0.4$. The [two-point entropy bound](single-defect.md#public-row-signs-preserve-support) gives
$$
                \Pr[f>R]\le \exp(-R^2/32).
$$
Indeed the same supporting forms give $\operatorname{Ent}(e^{tf})\le2t^2\mathbb E e^{tf}$ for $t>0$ and an upper tail $\exp(-u^2/8)$ above the mean.

Independent draws give a list of $\lceil 64(E+1)/R^2\rceil$ signs covering all the possible systems by a union bound. Signed test permutations leave $\mathcal K$ unchanged. The learner can choose a list by enumeration. For example apply the bound at $R/2$ with four times the list length, and search with slack up to $R$ using rational witnesses, shrinking them slightly toward zero for strict feasibility. The same tail calculation at $R/2\ge5$ applies. Neither the concentration nor the list needs (1).

## The dual objective and sparse supports

Use $z$ indexed by the columns of $C$ with weights $c_a=b$ on the output indices and $c_a=1+\delta$ on the input indices. Define
$$
 D(z)=\tfrac12\|Cz-s\|^2+\sum_a c_a|z_a|,\qquad D_0=D(0)=d/2 .
$$
All unmarked norms are Euclidean. A minimizer $z_*$ exists by coercivity. If $D$ has a subgradient of norm at most $\eta$ at $z$, the point $s-Cz$ satisfies $|(C^\top(s-Cz))_a|\le c_a+\eta$ for all $a$, by the subgradient formula for absolute value.

For a witness $w_0\in\mathcal K$ within $R$ of $s$, we have $|(C^\top w_0)_a|\le c_a-\delta$. Expanding $D$ gives
$$
 D(z)-D_0\ge\tfrac12\|Cz\|^2-R\|Cz\|+\delta\|z\|_1
             \ge\tfrac14\|Cz\|^2+\delta\|z\|_1-R^2 .                \tag{2}
$$
This estimate controls which coordinates can enter the computation, even in the presence of exact dependencies.

Maintain orthonormal columns $U$, initially none. For a trial center $t\in\mathbb R^{\dim U}$ use
$$
 F_t(z)=D(z)+\tfrac12\|U^\top z-t\|^2,\qquad
 Q=C^\top C+UU^\top .
$$
Here $\dim U$ denotes the number of columns. All iterates will satisfy $F_t(z)\le D_0+16R^2$. Thus $\|Cz\|\le\sqrt{68}R$, $\|z\|_1\le17R^2/\delta$ and $\|U^\top z-t\|\le\sqrt{34}R$. In particular $\|z\|\le d^3$ for large $d$.

At fixed $t$ take the update
$$
 z'=\operatorname{shrink}_{c/a}
    \big(z-(Qz-C^\top s-Ut+e)/a\big),\qquad a=4S,                 \tag{3}
$$
where $\operatorname{shrink}_q(y)_i=\operatorname{sign}(y_i)(|y_i|-q_i)_+$ and the gradient error satisfies $\|e\|\le d^{-60}$. Off the support of $z$ and all previously observed supports (which contain the support of $U$), a new nonzero requires
$$
       |(C^\top(s-w_0-Cz))_i|>\delta/2 .
$$
Apply (1) on any at most $k$ of these positions. Their count is bounded by $400 S R^2/\delta^2<k$ since $(1+\sqrt{68})^2<100$. Thus this is also a bound on the entire new set. Across $P$ steps the union has size at most $k$. The other changes to iterates below are doublings and resets to zero, which add no positions.

## Detecting directions of small curvature

Let $\Delta=z'-z$. If $\|\Delta\|\le d^{-24}$ return $z'$ as the inner answer. Otherwise test $\Delta^\top Q\Delta$ against $\nu\|\Delta\|^2$ with absolute error at most $d^{-55}$. In the low case
$$
           \|C\Delta\|^2+\|U^\top\Delta\|^2\le 2\nu\|\Delta\|^2.
$$
Append to $U$ the unit vector $u$ obtained by normalizing $(I-UU^\top)\Delta$, and restart the outer search. Then
$$
             \|Cu\|^2\le 2\nu(1+\sqrt S)^2/(1-2\nu)\le 9S\nu .
$$
At most $r$ such restarts are possible. Indeed $r+1$ columns would span a space on the union of encountered supports with every Rayleigh quotient at most $9S(r+1)\nu<\gamma$ by Cauchy–Schwarz. This contradicts (1) by the variational characterization of eigenvalues.

In the other case $\Delta^\top Q\Delta\ge(\nu/2)\|\Delta\|^2$. Restrict to the union of supports through the next update at this center, if taken. Its principal matrix $Q'$ satisfies $0\preceq Q'\preceq 2SI$ by (1). Since shrinking is coordinatewise and nonexpansive, restricting both updates to this union gives
$$
 \|\Delta_{\rm next}\|\le\|(I-Q'/a)\Delta\|+2d^{-60}/a
               \le (1-\nu/(16 S))\|\Delta\|+2d^{-60}/a .
$$
Here $(Q')^2\preceq aQ'$ and the restricted change has the same norm and quadratic form. Thus $N$ steps suffice for an answer or restart, starting from changes of polynomial size.

For the level bound, (3) gives a subgradient $(Q-aI)\Delta-e$ of $F_t$ at $z'$. The exact quadratic expansion and convexity of the absolute values give
$$
          F_t(z')-F_t(z)\le -(a-S)\|\Delta\|^2+d^{-60}\|\Delta\|.
$$
This uses $\Delta^\top Q\Delta\le 2S\|\Delta\|^2$ on the supports through the current update, so the level and support bounds hold inductively. The change is nonpositive before the last small step and increases the level by at most $d^{-60}$ on that step. At the inner answer $z'$ the full subgradient $v=(Q-aI)\Delta-e$ has norm at most $d^{-20}$, using $\|Q\|\le 2+md$.

## Choosing the centers and controlling every initial level

The target center is $t_*=U^\top z_*$. It has norm at most $R^2/\delta\le d^2$ by (2). At any inner answer, now called $z$, set $g=t-U^\top z$. The pair $(v,g)$ is a subgradient of the jointly convex function $(z,t)\mapsto F_t(z)$.

* If $\|g\|\le d^{-5}$, then $D$ has the subgradient $v+Ug$ of norm at most $2d^{-5}$. Finish.
* Otherwise
$$
 \langle g,t_*-t\rangle
      \le D(z_*)-F_t(z)+\|v\|\|z_*-z\|
      \le-\tfrac12\|g\|^2+o(d^{-12})\le-d^{-10}/4 .              \tag{4}
$$
Thus a central cut normal to $g$ keeps the ball of radius $d^{-14}$ about $t_*$ since $\|g\|\le\sqrt{34}R$.

An arbitrary proposed center $t'$ of norm at most $2d^2$ might be too far away for a sparse initialization. Start on its ray with $t=2^{-j}t'$ of norm at most one, using the least such nonnegative integer $j$. Start this inner iteration at zero. After an answer, if the algorithm has not finished, proceed as follows.

1. At $t=t'$ use (4).
2. At an earlier point, if the computed $F_t(z)$ exceeds $D_0+1/2$ at precision $d^{-55}$, comparing the joint subgradient with $(0,0)$ gives $\langle g,t\rangle\ge1/4$. Since $t'$ is a larger positive multiple of $t$, (4) still holds with $t'$ in place of $t$ on the left. Cut at $t'$.
3. Otherwise $F_t(z)\le D_0+1$. Double $t$ and start its iteration at $2z$. The identity
$$
 F_{2t}(2z)-D_0
     =2(F_t(z)-D_0)+\|Cz\|^2+\|U^\top z-t\|^2
$$
and (2) give an initial level at most $D_0+14R^2$. At the first point on the ray it was at most $D_0+1/2$. This proves all the level bounds by induction and costs at most $J_0+1$ points per ray.

Use central ellipsoid cuts starting from the ball of radius $2d^2$ centered at zero, resetting after each restart. For a center outside that ball simply cut with normal the center itself. Dimension zero needs only one inner solve. In dimension one bisect intervals. In dimension $l\ge2$ map the ellipsoid to the unit ball with the retained half at $x_1\le0$. The containing ellipsoid centered at $-e_1/(l+1)$ has radii $l/(l+1)$ along that axis and $l/\sqrt{l^2-1}$ on the others, by substituting $\|x_{2:l}\|^2\le1-x_1^2$. The log volume ratio is at most
$$
       -1/(l+1)+(l-1)/(2(l^2-1))=-1/(2(l+1)).
$$
All cuts retain the indicated ball at $t_*$, so $M$ trial centers suffice by comparing volumes. These computations use only small dense matrices. One may keep an affine map from the unit ball and update it by a rotation, scaling and translation. The step cap $P$ follows, including all restarts.

## Products and final rounding

Products by $C,C^\top$ to the stated tolerances use $O(m)$ bounded integer products by $A,A^\top$. For instance round each raw product input toward zero on a grid of denominator $d^{100}$. The error per raw application is at most $d^{-99}$ in norm by orthogonality. Input and output norms in the inner procedure are at most $d^6$ at large widths by the level bounds, and $m\le d$. Thus the errors of the gradient, Rayleigh comparison and function value are below the stated tolerances by the triangle inequality. Quantization uses comparisons on polynomially bounded integers. Orthogonalizing the *computed* changes and all ellipsoid arithmetic use exact-real operations. Each test of progress uses the current iterate, so no propagation estimate for a hypothetical exact run is needed.

At success compute $\widehat w$ approximating $s-Cz$ within $d^{-10}$ in norm. Set $w=\widehat w/(1+2\delta)$. The small subgradient and (2) yield
$$
 \|w\|_\infty\le1,\quad \|Tw\|_\infty\le\lambda-3h,\quad
 \|w-s/(1+2\delta)\|\le\sqrt{68}R+d^{-10}.
$$
Here every test row has norm one, and the $d^{-5}$ errors are smaller than the available margins.

To see the [rounding cost](clip.md#fast-rounding-from-a-loose-selector), write $w_j=s_j(1-2p_j)$ and put $Y=\max_i\sum_j u_{ij}^2p_j$. Initially Cauchy–Schwarz with $\|u_i^2\|_2\le\sqrt{S/k}$ gives
$$
      Y\le\delta+\tfrac12\sqrt{S/k}(\sqrt{68}R+d^{-10})\le2\delta .
$$
Round the $p_j$ down to a dyadic mesh at most $h/(2\sqrt d)$ at peak cost at most $h$. At successive places $a$ from that mesh through $1/2$, take $J$ where $p_j/a$ is odd. Move by $a s_j\sigma_j$ there, with $\sigma$ given by the loose selector for all $u_i$ and $A_{p_0,:}\odot s\odot u_i^2$ on $J$. One read row $p_0$ supplies the extra inputs. Their tests at this row give
$$
  Y_{\rm new}\le Y+aB\sqrt{S/k}\sqrt{Y/a},\qquad
  \sqrt{Y_{\rm new}}\le\sqrt Y+\tfrac12 B\sqrt{aS/k},
$$
since $\|u_{i,J}\|^2\le Y/a$. Thus throughout $\sqrt Y\le\sqrt{2\delta}+2B\sqrt{S/k}\le2\sqrt\delta$ by $R\ge10$ and the definitions. On one flat input use just the global orientation making $\sum p_j$ nonincreasing instead. The additional peak cost from the ordinary inputs is at most
$$
       4B\sqrt\delta\sum_{j\ge1}2^{-j/2}<10B\sqrt\delta<h .
$$
This gives signs with peak below $\lambda-h$. Use a final forward product to precision $h/10$ and accept an estimated peak at most $\lambda-h/2$. Cap every loop as above and abandon a trial if a required size bound fails, including the bound on the union of supports. These checks do not require knowing any eigenvalues. Correctness at acceptance holds on all consistent completions. In this solver the low eigenvalue count in (1) is used only to rule out $r+1$ detected directions.

## Approximate centers and a second use of the sparse spectrum

For deterministic **probes** we can replace the count of actual test systems by a count of approximate centers. Here we do not even assume the starters are near the intersection of the two boxes. The distinction matters because a small output error by itself need not give a bound on distance to that intersection. We will either obtain a mask or extract a linear obstruction, and choose another starter taking the earlier obstructions into account.

Keep the access assumptions and (1). Use the same $\delta,b,P,L,J_0$, but replace $R$ and set additional parameters as follows.
$$
\begin{split}
 n&=\lceil20(r+1)L\rceil,\quad K=10/\sqrt\gamma,\quad
 c_*=\max_i c_i,\quad F=(100c_*/\delta)^2,\\
 D_*&=100K n^2\sqrt F,\quad B_*=2\lambda\sqrt{n(J_0+1)},\\
 R&=\delta\sqrt{k/(1000 S P n)},\qquad Q_0=R/(100D_*).
\end{split}
$$
Assume $R\ge10^4 D_*(1+\sqrt S)(1+B_*)$, automatic for any polynomially growing $k$ at sufficiently large $d$.

**Cover assumption.** There are at most $\exp(E)$ known real matrices $T'$ of the same shape as $T$, $E=\widetilde O(k)$. Each has row norms at most one. On each remaining table, some center, after an arbitrary signed permutation of its rows, satisfies
$$
   \|Tw\|^2-\|T'w\|^2\le Q_0^2/100\quad(\|w\|_\infty\le1),\qquad
   \sum_{a,j}|T_{aj}-T'_{aj}|\le Q_0^2/(200b).                  \tag{5}
$$
The norm difference vanishes for the same bank on any two sign Hadamards by column orthogonality. Both spectral bounds (1) are only on the actual system.

**Claim.** The deterministic probe cost is still $\widetilde O(md)$, including at most $n$ attempts. For one flat input with centers from sign Hadamards, (5) permits $Q_0^2\sqrt d/(400b)$ changed cells of the raw table at arbitrary positions. For general centers the first inequality of (5) must be imposed separately. When $k=d/\mathrm{polylog}(2d)$ this can be $d^{3/2}$ divided by polylogarithmic factors. Such a cover does not imply (1).

### Starters with extra linear bounds

In each attempt we may specify a known subspace $W\subseteq\mathbb R^d$ of dimension at most $n(J_0+1)$. We can obtain signs $s$ with
$$
  \|\operatorname{proj}_W s\|\le B_* ,\qquad
  q_T(s):=\|(|Ts|-(b-h))_+\|\le Q_0 .                            \tag{6}
$$
For fair signs the first condition has probability at least $3/4$ by the expected squared projection. On any one center the argument for distance to both boxes applies at output radius $b-2h=\lambda-6h$ (the union bound is still below $0.6$). Except with probability $\exp(-Q_0^2/(3200 S))$ or less, the distance to the center's intersection is at most $Q_0/(10\sqrt S)$.

Condition on the first inequality of (6). This costs a factor at most $4/3$ in the failure bound. Hence a list of $O(1+S(E+1)/Q_0^2)$ such signs covers every center at this distance, by independent draws and a union bound. Find a list by enumeration, allowing distance $Q_0/(5\sqrt S)$ for strict rational witnesses as before. Take the candidate $s$ for the matching center and let $w$ be its witness, so $\|w\|_\infty\le1$ and $\|T'w\|_\infty\le b-2h$. Using (5) in the [edit estimate](alternating.md#obtaining-a-starter) gives
$$
 \|(T-T')w\|^2
   =\|Tw\|^2-\|T'w\|^2+2\langle (T'-T)w,T'w\rangle
   \le Q_0^2/50 .
$$
On any at most $k$ outputs, $Ts-T'w=T(s-w)+(T-T')w$ has restricted norm below $0.4Q_0$ by (1). Each output beyond $b-h$ requires a change larger than $h$, so there are fewer than $k$ such outputs since $0.4Q_0<h\sqrt k$. Thus $q_T(s)\le0.4Q_0$. Test the list on the actual table by products to precision $Q_0/10$, accepting estimated overshoot at most $0.7 Q_0$. This proves (6) and allows $W$ to depend on the observed products.

### Obtaining an obstruction when a starter fails

Run the solver with this $s$ and the new $R$. Stop the attempt early and store $z$ as a witness in either of the following cases, using estimates to accuracy $d^{-10}$ for $D(z)$ and $y=\|Cz\|$.

* At every initialization and after each shrink step, stop if estimated $D(z)<D_0-3R^2/4$ or estimated $y>7R$.
* Immediately before a doubling (so $F_t(z)\le D_0+1$), stop if estimated $y>3R/2$.

At all visited points $F_t(z)\le D_0+16R^2$ as before. To check this without a nearby point, a continuing point has $D(z)\ge D_0-R^2$, $y\le8R$ and $\|U^\top z-t\|\le\sqrt{34}R$. Before a doubling it has $y\le 2R$ and $\|U^\top z-t\|^2\le 2(R^2+1)$, so the doubling identity preserves the required initial bound. All level bounds on $\|z\|_1$ needed for precision and cuts follow directly from $D(z)\ge\|z\|_1$, including $\|z_*\|_1\le D_0$.

For the support induction put $q=(|C^\top s|-c+\delta)_+$, so $\|q\|\le Q_0$ by (6) and $\delta\le h$. Each fresh coordinate satisfies $q_i+|(C^\top Cz)_i|>\delta/2$. On any at most $k$ of them the norm is bounded by $Q_0+8\sqrt S R$, so again at most $400 S R^2/\delta^2$ enter. Across $nP$ steps the union still has size at most $k$. This proves the level and support bounds inductively by the same descent estimate. The inner detection, ellipsoid and final rounding proofs now apply within an attempt, using $8R$ in place of $\sqrt{68}R$ in the rounding estimate.

Every early stop satisfies
$$
      \langle s,Cz\rangle-\ell(z)>R\|Cz\|/4,\qquad
      \ell(z)=\sum_i c_i|z_i| .                                   \tag{7}
$$
Indeed the left side equals $y^2/2+D_0-D(z)$. For the first objective test use $D(z)<D_0-R^2/2$. For the large norm test use $y>6R$ and the level bound. At the doubling test use $y>R$ and $D(z)\le D_0+1$. In particular $y>0$. For the proof write $v=z/y$, so $\|Cv\|=1$ and $\|v\|_1\le\sqrt d$ by (7). Store the computed $z$ itself, which spans the same line.

### Which tests to add after failures

Let $V$ be the span of earlier witnesses, of dimension $l<n$. We construct $W$ so that a new witness normalized as above must satisfy
$$
                        \operatorname{dist}_2(v,V)>K.              \tag{8}
$$
The difficulty is that approximating $v$ in Euclidean norm alone can cost too much in the linear penalty $\ell$. A small number of common coordinate restrictions of $V$ suffice.

If $l=0$ use $W=0$. Otherwise for every power of two $t$ from one up to $2\sqrt d$ use the norm
$$
       N_t(u)=\inf_{u=a+b'}(\|a\|_1+t\|b'\|).
$$
Take a basis $u_1,\ldots,u_l$ of $V$ with $N_t(u_i)\le1$ such that the coefficients of any $u\in V$ are bounded in magnitude by $2N_t(u)$. Use decompositions $u_i=a_i+b'_i$ with $\|a_i\|_1+t\|b'_i\|\le1$. We give the charged construction below.

Let $J_t$ be the union of the largest $\lfloor t^2/(Fl)\rfloor$ entries in magnitude of each $a_i$. Then
$$
       |J_t|\le t^2/F,\qquad
       \|(u_i)_{J_t^c}\|\le(1+\sqrt{Fl})/t .
$$
After retaining $h'$ entries of an $\ell_1$ unit vector, the sum of squares of the rest is at most $1/(h'+1)$. Use all $l$ vectors $C((u_i)_{J_t})$, extended by zero before applying $C$, each computed within $d^{-10}$ in norm. Take $W$ to be the span of these computed images over all scales. This uses only $O(nJ_0)$ applications of $C$.

To prove (8), suppose $\|v-u\|\le K$ for $u\in V$, and set $A_0=\|v\|_1$. If $\|v\|\le K$ then
$\langle s,Cv\rangle\le\ell(v)+Q_0 K$ by (6), contradicting (7). Otherwise $l>0$ and $A_0>K$. Take $t$ in $[A_0/K,2A_0/K)$. Write $J=J_t$. Since $N_t(u)\le A_0+tK\le3A_0$, the coefficients of $u$ are bounded by $6A_0$. Consequently
$$
 \|v_{J^c}\|\le K+6A_0 l(1+\sqrt{Fl})/t\le D_*,
 \qquad \|C(u_J)\|\le1+\sqrt S(K+D_*) .
$$
For the latter use (1) on the union of all observed supports, which contains $u_J$ and $v$. The distance of $C(u_J)$ to $W$ is at most $6A_0 l d^{-10}$ by linearity and the coefficient bound. Hence
$$
\begin{split}
 \langle s,Cv\rangle
 &\le B_*(1+\sqrt S(K+D_*))+o(1)
           +c_*\sqrt{|J|}K+\ell(v_{J^c})-\delta\|v_{J^c}\|_1
           +Q_0(K+D_*)\\
 &< \ell(v)+R/4 .
\end{split}
$$
In the first line apply (6) to $C(u_J)$ via its projection onto $W$ and the coordinate bounds $|C^\top s|\le c-\delta+q$ to $(v-u)_J$ and $v_{J^c}$. In the second, $c_*\sqrt{|J|}K\le 2c_* A_0/\sqrt F\le\delta A_0$, absorbed by $\ell(v_J)+\delta\|v_{J^c}\|_1$. The remaining terms fit by the choices of $D_*,Q_0,R$. This contradicts (7) and proves (8).

### Counting failures

If $n$ attempts failed, let $D$ be the union of supports and project the normalized witnesses onto the eigenspace of $C_{:,D}^\top C_{:,D}$ below $\gamma$. Its dimension is at most $r$. The complementary part of each witness has norm at most $1/\sqrt\gamma$ since $\|Cv\|=1$, and each full norm is at most $\sqrt d$.

By (8) the volume of their parallelepiped exceeds $K^n$. Expand the determinant in their span after orthogonally projecting both parts there. Terms with more than $r$ low-space columns vanish. Bounding all remaining terms by products of column norms as in [learning error directions](learned-errors.md#the-number-of-failed-checks) gives at most
$$
                 2^n d^{r/2}\gamma^{-n/2}<K^n .
$$
This contradiction proves the claim. The solver's columns $U$ reset on each attempt. Only the span $V$ of earlier witnesses persists. All extra loops, list lengths and product counts are polylogarithmic. Enumeration for the starters precludes a charged near-linear conclusion from this argument under an approximate count assumption alone.

### Computing the bases in charged time

Use exact-real operations on the known data. We can separate the ball $N_t(u)\le1$ and produce a minimizing decomposition in $\widetilde O(md)$ time. If $u$ has at most $t^2$ nonzero entries, use $a=u$ and $b'=0$, with a supporting vector equal to the signs on its support and zero elsewhere. Otherwise choose $\theta>0$ with
$$
       \sum_j\min(1,u_j^2/\theta^2)=t^2
$$
by sorting the magnitudes, scanning the intervening intervals with suffix sums of squares, and using a square root. Set $q_j=\operatorname{clip}_{[-1,1]}(u_j/\theta)$ and $b'=\theta q$, $a=u-b'$. Then $\|q\|_\infty\le1$, $\|q\|\le t$ and $\langle q,u\rangle=\|a\|_1+t\|b'\|$. The first case has the same properties with the stated supporting vector. Hölder and Cauchy–Schwarz bound this functional by the cost of every decomposition, giving the assertion.

In orthonormal coordinates on $V$ the ball contains the Euclidean ball of radius $1/t$ and lies in the unit ball. Start with the orthonormal basis divided by $t$. For each current coefficient functional $\phi_i$ try to find a point in the norm ball with $\phi_i\ge3/2$. Use central ellipsoid cuts starting from the Euclidean unit ball, with the separating functional just given or the violated linear inequality. If the maximum $M_i$ of $\phi_i$ on the norm ball is at least two, this intersection contains a Euclidean ball of radius $1/(8t)$. Indeed mix a maximizer with weight $7/8$ with the whole inner Euclidean ball, using $-M_i$ as a lower bound there. Thus $O(l^2\ln(8t))$ cuts suffice to find a point or conclude $M_i<2$ by the earlier volume calculation.

On success replace basis vector $i$ by the point and restart the tests. The absolute determinant increases by a factor at least $3/2$ from initial value $t^{-l}$ and never exceeds one. When all tests fail, symmetry and homogeneity give the required coefficient bound. All repeated counts are polylogarithmic, and the decompositions come from the same norm procedure.

### A charged instance with approximate centers

It now suffices in charged time to generate (6) in $\widetilde O(md)$ work each time a new $W$ is specified. One case of (5) where this works uses a polylogarithmic list of sign tables with [available circuits](../kh-sprint-2026-12-19/h1/circuit.md) of size $\widetilde O(md)$, including setup, applied to the original normalized bank. The spectral hypothesis and the ordinary selector and products still concern the actual table.

For each center, use an orthonormal basis of $W$ of size $g$. Add $g$ input vectors, each equal to one basis vector multiplied coordinatewise by the center's first raw row. Obtain that row by the transposed circuit at a coordinate vector. Run the [scan potential](../kh-sprint-2026-12-19/h1/scan.md) by the center circuit, using the full label count for the work and step parameters, but keeping $\lambda=\sqrt{2\ln(4md)}$ for all tests. Initialize total mass $0.99$ uniformly over the original $2md$ oriented labels and $0.01$ uniformly over the $2gd$ added ones, giving all mass to the original bank if $g=0$. Keep any zero input slots with zero coefficients.

For clarity, the clipped scalar exponential bound of the scan proof uses this $\lambda$, and the derivative bound can only decrease from using the larger bank's parameter. Initial mass one and relative multipliers suffice for its potential argument. The inner weighted inequality already handles arbitrary nonnegative masses after normalization. Thus the same run gives final weight sum below $1.5$ and
$$
          e^{\lambda\sigma z_{ip}}
              \le e^{\lambda^2/2} W_{ip\sigma}^{\rm final}/W_{ip\sigma}^{\rm initial}
$$
on each normalized signed output $z_{ip}$ before orientation. On the original inputs the peak is at most $\lambda-\ln(1.98/1.5)/\lambda<b-2h$. On the extra inputs it is at most $\lambda+\ln(75g/m)/\lambda\le2\lambda$ when $g>0$ and $d$ is sufficiently large. In particular the first output of each extra input controls its basis coefficient, giving the projection bound in (6).

For the matching center the mask itself is a witness $w=s$ in the edit estimate. Test the candidates by actual products as before. All these operations fit $\widetilde O(md)$ in the exact-real circuit model, including the scan algorithm's large integer registers. The extra inputs are only for obtaining a starter on a known circuit. For the unknown table a flat original bank still needs its ordinary single-input loose selector only.

## A separate full flat response with ordinary loose selectors

There is also a way around the linear system in [the response construction](linear-response.md) for the **full flat test alone**. Keep the transpose bounded-integer products and the forward selector on subsets. Suppose $E=\widetilde O(d)$ bounds the log number of tables in the known finite promise and a transpose loose selector can handle a polylogarithmic bank with the same factor $B$. Fix inverse-polylogarithmic $0<\epsilon<1/2$. With polylogarithmically many calls and unrestricted computation one can find a short list of real vectors $v$ with
$$
 \overline{v_j^2}\ge1-\epsilon,\qquad
 \overline{(Hv)_i^2}\le1+\epsilon
$$
for every coordinate and output, all values bounded by polylogarithms. Bars are empirical averages. For every nonnegative weighting of the full flat outputs with sum one the mean weighted excess is at most $\epsilon/100$. Indeed the construction below gives average total squared norm at least $d$ and output second moments at most $1+\epsilon/100$.

Put $\alpha=\epsilon^2/(100B^2)$. There is a public list of $g=O((E+d+1)/(\alpha^2 d))$ diagonal sign modulations $D_l$ such that for every table, every sign vector $t$ and every coordinate set $J$,
$$
        \overline{\|(H^\top D_l t)_J\|^2}\le |J|+\alpha d.         \tag{9}
$$
Indeed for fixed $t$, independent modulations give fair signs, and the quadratic matrix $H_{:,J}H_{:,J}^\top$ is a projection of rank $|J|$. At parameter $u=\alpha/4$ the [Gaussian moment bound](filtered.md#failure-probability) gives log moment at most $u|J|+2u^2d$. Thus failure has probability at most $\exp(-g\alpha^2 d/8)$, enough for the union over $\exp(E)4^d$ choices. Choose the modulations by search.

Apply the transpose loose selector to all the diagonal vectors at once, obtaining $t$. Use the vectors $v_l=H^\top D_l t$, known by transpose products, with $\|v_l\|_\infty\le B$ and $Hv_l=D_l t$. If $J$ denotes positions with mean square below $1-\epsilon$, (9) on its complement and total square $d$ imply $|J|\le\alpha d/\epsilon$. A single forward loose selection $v_0$ on $J$, padded by zeros, satisfies $\|Hv_0\|_\infty^2\le B^2\alpha/\epsilon$. In a list of length $g+1$ multiply the first $g$ vectors by $\sqrt{(g+1)/g}$ and the repair by $\sqrt{g+1}$. This adds one unit of second moment on $J$ and at most $\epsilon/100$ to each output. Use zero for an empty repair.

For example on the order-four Walsh table the transpose of the all-plus vector gives $(2,0,0,0)$ in normalized scaling. Its outputs all have magnitude one, but three input coordinates are missing. This illustrates the reason for (9) and the repair. These particular modulations need not control the changed tests $H\operatorname{diag}(1-s_j^2)$ during a relative walk.

## Range and next question

A flat unconditional estimate on the multiplicity in (1) is $|I||J|/[d(1-\gamma)^2]$ for $\gamma<1$, by the squared Frobenius norm. At $k=O(\sqrt d\,\mathrm{polylog}(2d))$ this is polylogarithmic when we take $\gamma=1/2$, allowing the nearby-point result for log counts of that size with the two access assumptions.

The same range also works for a bank with pairwise absolute inner products at most $K/\sqrt d$ between distinct columns of $C$, for polylogarithmic $K$. Every Gram matrix in (1) differs from identity by Frobenius norm at most $kK/\sqrt d$, bounding $S$ by $1+kK/\sqrt d$ and the count at $\gamma=1/2$ by $4k^2K^2/d$. For instance let $d=q^2$ with $q$ a power of two and use Walsh rows $\chi(ax+by)$ on $(x,y)\in\mathbb F_q^2$ with a nontrivial additive sign character. Use $q$ inputs $\chi(txy)/q$ indexed by $t\in\mathbb F_q$. Within one input the tests are orthonormal. Between different inputs summing over $y$ leaves one $x$ and magnitude $1/q$ after normalization. Coordinate tests have the same bound. Thus the restricted hypothesis can hold when the global squared operator norm is $1+\sqrt d$. This example concerns the spectrum only.

At the larger $k=d/\mathrm{polylog}(2d)$ one needs more. At square Walsh orders a subgroup of size $\sqrt d$ and its annihilator already give a singular value one. More generally take the normalized indicators of selected cosets of the subgroup. They have disjoint supports and all transforms are supported on the annihilator. Thus taking $a$ cosets with $a\sqrt d+\sqrt d\le k$ gives at least $a$ unit singular values.

The obstruction in this proof is more specific than the uniform hypothesis. Only the changes actually collected by the algorithm need a multiplicity bound. Can their count be controlled, or can a whole group of these exceptional directions be corrected at once, using additional structure of sign Hadamards? Neither the access hypotheses nor this spectral condition is established for unrestricted HS.
