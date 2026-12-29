# How many masks fit in one peak budget?

Write $N=md$, $R=\sqrt{2\ln(4N)}$, and use a raw sign matrix $A$ of order $d$. At any nonzero input $x_i$, divide by its norm to get $u_i$. For a list of $k\ge1$ sign masks define the response vector
$$
 Z_{ip}=\left(\sum_j A_{pj}u_{ij}s^{(a)}_j\right)_{1\le a\le k}.
$$
Omit zero inputs. We ask for $\|Z_{ip}\|_2^2\le R^2$ for all $i,p$. This is the **sum** over masks, under the same budget as one mask. Either member of a successful pair satisfies [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). This is one way to keep both outputs motivated by [Golay–Rudin–Shapiro recursion](https://arxiv.org/abs/2108.07318). We impose no shift or reflection relation.

Two masks always suffice in the sense that a pair exists for sufficiently large $N$. A [deterministic construction](rounding.md) has scan or circuit cost. For arbitrarily large dimensions even **seven** masks need not fit in this same budget. Neither result separates adaptive HS from near-linear time. The intermediate cases $k=3,4,5,6$ are left undecided here.

## Two by circle projection

Draw the two masks independently, with all signs independent and fair. Fix $i,p$. Any unit projection of $Z_{ip}$ is a sum of independent signs with squared coefficients summing to one. For such a sum $S$ we use [Pinelis, Theorem 1.1, equations (1.7)–(1.8)](https://emis.de/ft/42952#page=3). With $\phi$ the standard Gaussian density, the theorem and the elementary Gaussian tail bound give
$$
 \Pr(S\ge t)\le \phi(t)\left(\frac1t+\frac{14.2}{9+t^2}\right)
 \le (1+14.2/t)\frac{\phi(t)}{t} \qquad(t>0).
$$
At $t=\sqrt{R^2-1}$ a point of length at least $R$ has projection at least $t$ on a fraction at least $\arcsin(1/R)/\pi\ge1/(\pi R)$ of the circle. Average over an independent uniform angle and sum over all cells. The probability of any violation is bounded by
$$
 N\pi R(1+14.2/t)\frac{\phi(t)}t
 =\frac{\sqrt{\pi e/2}}4\,\frac Rt(1+14.2/t).
$$
This is below $0.98$ for $t\ge16$. The explicit cutoff is only sufficient. The bound gives positive success probability without any table reads. Finding a particular pair deterministically is a separate issue.

## Why exact equality is too strong

Classical complementarity suggests asking for $\|Z_{ip}\|^2=k$ identically. Even one real input can force $k\ge d$ for that identity. For all $1\le k<d$ at once take $x_j=B^{2^j}$ at $j=0,\ldots,d-1$ with $B=2d+2>2k+1$. Expand the identity on one row before normalizing. Diagonal terms cancel. The remaining powers $B^{2^j+2^\ell}$, $j<\ell$, are distinct with integer coefficients $2A_{pj}A_{p\ell}\sum_a s^{(a)}_j s^{(a)}_\ell$ of magnitude at most $2k$. Divide by the smallest power and reduce modulo $B$, then iterate. Every coefficient must vanish. This would require $d$ mutually orthogonal nonzero columns in $\mathbb R^k$. For a sign Hadamard, all $d$ rows as masks attain equality for all inputs by orthogonality. The [block construction](blocks.md) explains the very different situation for a flat input.

## Why seven can exceed the budget

We give a probabilistic construction on a genuine Hadamard using the [two-stage block representation](../kh-sprint-2026-12-19/h1/compact.md) and the sparse support idea from [the paired-sign example](../h-followup/golay.md). Put $m=1$, $d=2^n$ with $n$ sufficiently large, $g=2^{\lceil2\log_2 n\rceil}=\Theta(R^4)$, $h=d/g$. With Walsh characters of the appropriate lengths set
$$
 A[(a,b),(u,v)]=\chi_a(u)\,\epsilon_{bu}\,\chi_b(v),
 \quad a,u\in\mathbb F_2^{\log_2 g},\quad b,v\in\mathbb F_2^{\log_2 h}.
$$
The $\epsilon_{bu}$ are independent fair signs. Row orthogonality follows by summing over $v$ when the two $b$ differ, and over $u$ otherwise. Take $x_{u,v}=1_{\{v=0\}}$.

Fix $k=7$ masks, possibly repeated. Write $w_u\in\{\pm1\}^k$ for their active sign columns. For one $b$ the responses and common covariance are
$$
 Z_a=g^{-1/2}\sum_u\chi_a(u)\epsilon_{bu}w_u,\qquad
 \Sigma=g^{-1}\sum_u w_uw_u^\top .
$$
These experiments are independent across $b$. The trace of $\Sigma$ is $k$. Write $\lambda_{\max}=1+\delta$.

### Uniform scalar lower bound

If $\theta$ is any unit vector with $\sigma^2=\theta^\top\Sigma\theta\ge1$, then with $T=\theta\cdot Z_a$ there is a constant $c>0$ independent of $n$, the masks and the direction such that
$$
 \Pr(T>R)\ge c R^{-1}e^{-R^2/(2\sigma^2)}. \tag{1}
$$
Indeed put $c_u=\chi_a(u)\theta\cdot w_u$ and tilt the product distribution by $e^{\lambda T-K(\lambda)}$, where $\lambda=R/\sigma^2$ and $K(z)=\sum_u\ln\cosh(z c_u/\sqrt g)$. Since $|c_u|\le\sqrt k$, Taylor's bounds give
$$
 K(\lambda)=\lambda^2\sigma^2/2+O_k(R^4/g),\qquad
 K'(\lambda)=R+O_k(R^3/g)=R+O_k(1/R).
$$
The signs remain independent with probabilities in $[1/4,3/4]$ for large $n$. Some common value $c_*$ with $|c_*|\ge1/2$ occurs on $\ell=\Omega_k(g)$ positions. This follows from the second moment lower bound, the uniform upper bound and at most $2^k$ possible coefficients. The other terms are within $2\sqrt k$ of their tilted mean with probability at least $3/4$ by the variance bound $k$. Conditional on any such outcome, the equal-coefficient terms form an affine binomial with step $2|c_*|/\sqrt g$. The interval $(R,R+1/R]$ contains $\Omega_k(\sqrt g/R)$ sites, each within $O_k(\sqrt\ell)$ counts of the tilted binomial mean. By Stirling each has mass at least $c_k/\sqrt\ell$. Undo the tilt using $e^{K(\lambda)-\lambda(R+1/R)}$ to obtain (1).

### Many directions and independent experiments

If $\delta\ge1000\ln R/R^2$, the top direction at one $a$ already gives probability at least $c gR^5 e^{-R^2/2}$ for large $R$. Indeed the gain in the exponent is $R^2\delta/[2(1+\delta)]\ge(500/7)\ln R$.

Otherwise the smallest eigenvalue is at least $1-6\delta$. The cap of unit directions with positive component at least $\sqrt{6/7}$ on the top eigenvector has variance at least one. In a fixed patch of this cap choose a grid with separation $100\sqrt{\ln R}/R$ in Euclidean distance, obtaining $\Theta((R/\sqrt{\ln R})^6)$ directions. For instance project onto the six perpendicular coordinates and use a fixed small cube inside the image.

At the same $a$, two distinct directions both exceeding $R$ require their sum to exceed $2R$ when paired with $Z_a$. Its variance is at most $4(1+\delta)(1-2500\ln R/R^2)$. The exponential moment inequality $\cosh z\le e^{z^2/2}$ bounds the joint probability by
$$
 \exp\left(-\frac{R^2}{2(1+\delta)(1-2500\ln R/R^2)}\right)
 \le e^{-R^2/2}R^{-30}
$$
for all sufficiently large $R$. Across different $a,a'$ the covariance is $\Gamma_{a+a'}$ where $\Gamma_c=g^{-1}\sum_u\chi_c(u)w_uw_u^\top$. By Walsh Parseval $\sum_c\|\Gamma_c\|_F^2=k^2$. Greedily keep $\Omega(g)$ indices with pairwise covariance operator norms at most $1/4$, deleting at most $1+16k^2$ candidates per choice. Across these indices the same sum test gives at most $\exp(-R^2/(1+\delta+1/4))\le e^{-0.7R^2}$.

There are $O(R^{10})$ events. Summing (1) and subtracting the joint bounds over all pairs gives a violation at this $b$ with probability at least
$$
 c' g R^5 e^{-R^2/2}/(\ln R)^3.
$$
Indeed even $O(R^{20})$ copies of either joint bound are negligible at this scale. The same lower bound holds in the first eigenvalue case. Across the $h$ experiments, since $e^{-R^2/2}=1/(4d)$, the probability of no violation is at most $\exp(-c''R^5/(\ln R)^3)$. There are only $2^{7g}=\exp(O(R^4))$ active choices. A union bound now gives an $A$ defeating all seven-mask lists. Any larger list satisfying the same sum bound would give a seven-mask sublist. This concerns the stronger sum criterion only.
