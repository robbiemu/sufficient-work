# Exactly how much one-bit price information can moments miss?

The [bounded calibration theorem](calibration.md) fixes one continuous distribution of magnitudes. Here **the two compared sources still have the same magnitude law as each other**, but we allow that law to vary across pairs, including finite tables. We ask how badly two prices can disagree after matching moments of order $s$. The joint answer is exactly a best uniform approximation error, and has order $1/s$ even with **mixed moments involving singular values**. The separate answer approaches a fixed positive constant.

## Statement

Use $X=RZ,\ Y_1=S,\ Y_2=Z$, where $R$ is an independent fair sign, $Z\in[\ell,1]$, $\ell=7/8$, and $\Pr(S=-1)=q=1/16$. Use the [two losses, installed books, one-bit allocation and observation rules](calibration.md#fixed-problem-and-scope) there. Write $\nu$ for the arbitrary magnitude law, $p(z)=\Pr(S=-1\mid Z=z)$ and $\mu=p\nu$ for the reversal measure, of total mass $q$. The proof of the [exact curve](calibration.md#exact-curve-when-the-law-is-known) uses only the support and $q$, so applies verbatim with averages over $\nu$. Quantiles can split atoms. In particular for the joint sender,
$$
 H_J(\lambda)=4\int f_\lambda\,d\mu,\qquad
 f_\lambda(z)=\min(z,\lambda z^2),
 \quad \sup_b|P_a(b)-P_c(b)|=\sup_\lambda |H_a(\lambda)-H_c(\lambda)|.
$$
Here $b=B-d_2$ and $P$ is the first excess over $d_1$. The two floors are known from $\nu$. A fixed budget must refer to the same $B$ within a pair.

Match all monomials of total degree at most $s\ge2$ in either list.

1. The signed inputs and products $(X,Y_1,Y_2,F,G)=(RZ,S,Z,RZS,RZ^2)$.
2. The same list **augmented** with the singular values of the individual factors, products, and both horizontal concatenations $[Y_1,Y_2]$ and $[F,G]$. These add only quantities among $1,Z,Z^2,\sqrt{1+Z^2}, Z\sqrt{1+Z^2}$ and repetitions.

Even in list 1, the entire joint law of the specified singular values agrees, by the common $\nu$. List 2 also matches their low-degree products with the signed variables. Neither list supplies the joint law of signs conditional on the magnitudes.

Let $\Delta_s$ be the supremum, over all matching pairs and all common feasible budgets, of the absolute difference of optimal first errors. For either list:

* **Joint** $\Delta_s=\Theta(1/s)$ with the exact formula below. A finite pair attains the supremum. Even the restriction $0\le p\le1/8$ leaves the maximum unchanged.
* **Separate** $\Delta_s=4q=1/4$ as a supremum. There are finite examples arbitrarily close, all with the same second budget $B=1$. This uses unrestricted dependence.

With fixed summaries and known $\nu$, half the corresponding worst diameter is the minimax absolute error for unrestricted estimation of the whole curve. Indeed one can take the midpoint of the possible price interval at each budget. This is an information statement. It supplies no guarantee that these midpoints are cheap to compute or achievable by one policy.

## Exact joint diameter

For a measured feature $\psi$, let
$$
 w_\psi(z)=\mathbb E_R[\psi\mid z,S=-1]-\mathbb E_R[\psi\mid z,S=1].
$$
Evaluate its formula even on a sign of zero probability. Let $W$ be the span of these functions and the constant. Matching expectations is precisely matching integrals of $W$ against $\mu$ because the all-positive-sign contribution depends only on $\nu$. Write $E_W(f)=\inf_{w\in W}\|f-w\|_\infty$ on $[\ell,1]$. Then
$$
 \boxed{\displaystyle\Delta_s=8q\max_{1\le\lambda\le1/\ell} E_W(f_\lambda)}
                                                                \tag{4}
$$
for the joint sender. The formula also applies to any finite collection of continuous features with $z,z^2\in W$. Outside that multiplier range the functions are multiples of $z^2$ or $z$. On the range the maximum exists by continuity. The upper bound follows by subtracting any $w\in W$ inside the integral difference and using the masses $q$.

For the reverse bound fix a maximizing $\lambda$ and a best approximant $w$, which exists in the finite-dimensional space. If its error $e$ is positive, let $v(z)$ evaluate a basis of $W$. Zero belongs to the convex hull of
$$
       \operatorname{sign}(f_\lambda(z)-w(z))\,v(z)
       \quad\text{at all points with } |f_\lambda(z)-w(z)|=e .
$$
Otherwise strict separation on this compact set gives a direction in $W$ that decreases the error on a neighborhood of the extreme points. A sufficiently small step keeps the remaining compact set below $e$, a contradiction. By linear dependence reduction one needs at most $\dim W+1$ such points. The resulting signed weights annihilate $W$ and have total absolute mass one. Since constants are in $W$ their positive and negative parts each have mass $1/2$. Double them to get disjoint probability measures $A,D$ with
$$
             \int f_\lambda\,d(A-D)=2e.
$$
Use $\nu=(A+D)/2$, $\mu_a=qA$, $\mu_c=qD$. Conditional reversal probabilities are zero or $2q$ and every required integral matches. Equation (2) of the [calibration proof](calibration.md#exact-curve-when-the-law-is-known) gives equality in (4). The common budget exists since the two finite curves are continuous and eventually constant. Mixing both reversal laws halfway back toward $q\nu$ keeps $p$ between $q/2$ and $3q/2$ and retains half the diameter.

### Ordinary signed moments

For list 1, $W$ is the space of all polynomials of degree at most
$$
 n_s=\begin{cases}2s-1&s\text{ even},\\2s-2&s\text{ odd}.\end{cases}
$$
Only terms having even $R$-power and odd $S$-power survive in the difference. They have $Z$-power at most $2s-1$, and the only candidate at that power is $FG^{s-1}$, which requires even $s$. Conversely $S$ supplies degree zero, and for $s=2$ use $S,SY_2,FX,FG$ for degrees zero through three. For $s=3$ add $SG^2$. Multiplying a lower order witness by $G^2$ raises its power by four at cost two. This proves the formula by induction.

### Upper rate for both lists

Put $u=1/\lambda$ and $L=1-\ell$. Use
$$
 f_\lambda(z)=\tfrac12\big(z+z^2/u-(z/u)|z-u|\big).
$$
The cosine series of $|\sin t|$ has constant term $2/\pi$ and coefficient $-4/(\pi(4j^2-1))$ at $\cos(2jt)$, $j\ge1$, by integration on $[0,\pi]$. It converges absolutely and equals the function by uniqueness of Fourier coefficients. Each $\cos(2jt)$ is a polynomial of degree $2j$ in $\sin t$. Truncating at $k=\lfloor(n_s-1)/2\rfloor$ approximates $|y|$ on $[-1,1]$ within $2/(\pi(2k+1))$ by the telescoping coefficient tail. Apply this to $y=(z-u)/L$ and multiply by $Lz/(2u)$. Thus $E_W(f_\lambda)\le L/(\pi\ell(2k+1))$.

### Lower rate including mixed spectral moments

We include details because replacing all the spectral features by polynomials without checking them would leave a gap. Let $u=15/16,\ w=\sqrt{1+u^2},\ \delta=1/64$. For $-1\le y\le1$ put
$$
 c=1+2\delta^2 y^2,\qquad d=2\delta y\sqrt{1+\delta^2 y^2},\qquad
 z=uc+wd,\qquad \sqrt{1+z^2}=wc+ud .
$$
The last identity follows from $c^2-d^2=1$. Here $|z-u|<1/16$ and $z-u$ has the sign of $y$, directly from $w<3/2$ and the formula. Each feature in list 2 has degree at most two in $z,\sqrt{1+z^2}$ after fixing the signs. Consequently the even part in $y$ of every member of $W$ is a polynomial of degree at most $4s$, since odd powers of $d$ drop out.

Take $\lambda=1/u$. In the even part of $f_\lambda$ the first two terms are polynomials of degree at most four. The subtracted term has even part
$$
        w\delta\,|y|\,g(y),\qquad
        g(y)=(1+4\delta^2 y^2)\sqrt{1+\delta^2 y^2}.
$$
Indeed the even part of $z|z-u|$ is $uw(2c-1)|d|$. Symmetrizing cannot increase the supremum error. An approximation with error $e$ thus gives a degree-$4s$ polynomial approximating $|y|g(y)$ to within $e/(w\delta)$.

Two elementary estimates finish the argument.

1. Any polynomial of degree at most $8s$ misses $|y|$ somewhere by at least $1/(72\pi s)$. To see this, put $N=4s$, $y=\sin t$, average over $t$ uniform on a full period, and test the error against
   $$
     K_N(2t)\cos(4Nt),\qquad K_N(a)=\tfrac1N\Big|\sum_{j=0}^{N-1}e^{ija}\Big|^2 .
   $$
   The average absolute weight is at most one. Expanding the square gives nonnegative cosine weights at $2k$ for $N+1\le k\le3N-1$ with sum $N$. They annihilate the polynomial since $2(N+1)>8s$. The average of $|\sin t|\cos(2kt)$ is $-2/(\pi(4k^2-1))$. Thus the absolute test integral is at least $1/(18\pi N)$.
2. A polynomial of degree at most $4s$ approximates $1/g$ within $4(4\delta^2)^{s+1}$ and has sup norm at most two. Multiply the order-$s$ power series truncations in $y^2$ of the reciprocal linear and reciprocal square-root factors. The first uses a geometric series and the second has absolute coefficients $\binom{2j}{j}/4^j\le1$ before scaling. The two geometric tail bounds give the claim.

Multiply the two approximants using $\|g\|_\infty\le2$. The resulting degree-$8s$ approximation to $|y|$ has error at most
$$
              2e/(w\delta)+8(4\delta^2)^{s+1}.
$$
The last term is bounded by $1/(144\pi s)$ for every $s\ge2$, so $e\ge w\delta/(288\pi s)$. This proves the lower rate even for list 2. All its sign-difference features are in the span of $1,z,\ldots,z^{2s}$ and $\sqrt{1+z^2}$ times powers up to $2s-1$. Thus the finite witness from (4) needs at most $4s+2$ distinct magnitudes.

## Separate diameter

Every first excess lies in $[0,C]$ where $C=4\int z\,d\mu\le4q$. Choose an arbitrarily short interval $[1-\epsilon,1]$ within the support range. Take more distinct magnitudes there than $\dim W$. Linear dependence of the evaluation vectors yields disjoint probability measures $A,D$ with equal $W$-integrals, by the positive and negative part argument above. Put
$$
             \nu=(1-q)A+qD .
$$
On this **same** magnitude law use $p_a=q$ everywhere, and $p_c=1$ on the support of $D$, zero elsewhere. Both have the same measured summaries. In the first, no switch is profitable separately. In the second, $|X|$ tells the sender the reversal perfectly. At $B=1$ every beneficial switch fits and the first excesses differ by $C\ge4(1-\epsilon)q$. This proves the supremum. Equality at $4q$ would require $C=4q$, so all reversal mass in both laws would be at $z=1$ since the $z$-integral matches. They would then be the same law. Exact magnitude observations matter.

## Interpretation for OP4

On bounded inputs moments eventually control **joint** distortion uniformly on this class. No fixed order controls separate distortion uniformly to a small tolerance. This is compatible with [the all-orders overloaded example](separation.md), where bounded-support polynomial approximation no longer applies. With a fixed public *continuous* marginal and freely chosen expectation queries the [estimation](calibration.md) and [policy](policy.md) rates compare different resources. The trigonometric estimate here analyzes polynomial approximation only. It makes no claim of a fast quantizer designer or practical savings.

[Exact controls](diameter.py) · [Transcript](diameter.txt)
