# When bounded products suffice for a transcript

The [direct sum](../h-geometry/amplification.md) makes deterministic near-linear access to exact polynomially bounded integer products necessary for [HS in scalar probes](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Here is a partial converse. It measures a transcript by the **mean** peak of random signs against the whole set of possible rows. The [transcript objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) uses the minimum instead.

Use raw sign matrices $A$, normalized bank rows $u_i=x_i/\|x_i\|_2$ or zero, $1\le m\le d$ and $\lambda=\sqrt{2\ln(4md)}$. Larger banks can pay for a scan. For a valid transcript $\tau$ let $R_\tau$ be the union of the rows of all compatible matrices, up to sign. With independent fair signs $\xi_j$ put
$$
 B=\mathbb E_\xi\max_{i,\,r\in R_\tau}
       |\langle \xi,u_i\odot r\rangle|.
$$

**Result.** Starting at $\tau$, a deterministic selector needs at most
$$
 \widetilde O\big(m(1+B)^4\big)                                     \tag{1}
$$
adaptive forward products $Av$ with polynomially bounded integer $v$, with arbitrary computation and no other matrix access. It attains the original threshold $\lambda$ for the raw normalized sums. The promise can be any known nonempty finite family of sign tables. Orthogonality is unnecessary. If $Q$ scalar probes suffice per product, including setup, the total charge is $|\tau|$ plus $Q$ times (1). The algorithm can enumerate every surviving table, all $2^d$ signs for $B$ and a search space of direction lists. No near-linear computation bound follows.

Consequently, given near-linear product probes, it suffices to make the **expected** worst compatible peak polylogarithmic using $\widetilde O(md)$ probes. The expectation need not meet $\lambda$ or even be of its order. A super-near-linear probe obstruction under the product hypothesis would also obstruct that weaker goal. We do not know whether cheap products alone imply either goal on arbitrary supplied Hadamards.

There is an equivalent way to test the hypothesis up to polylogarithms. It suffices that a fraction $\rho\ge\exp(-\mathrm{polylog}(2d))$ of the masks pass simultaneously on all completions at some **relaxed** threshold $b=\mathrm{polylog}(2d)$. Indeed for each $i$ let $Z_i$ be the peak over $R_\tau$ for that input. Revealing the mask in coordinate order, the two possible conditional means at coordinate $j$ differ by at most $2|u_{ij}|$. The conditional moment generating function of the centered increment is bounded by $\exp(t^2 u_{ij}^2/2)$ by the cosh inequality. Thus $Z_i-\mathbb E Z_i$ has moment generating function at most $\exp(t^2/2)$ for every real $t$. The lower tail and $\Pr(Z_i\le b)\ge\rho$ give $\mathbb E Z_i\le b+\sqrt{2\ln(1/\rho)}$. Taking the expected maximum over inputs adds at most $\sqrt{2\ln m}$. In the other direction $B$ itself gives $\rho\ge1/2$ at $b=2B$ by Markov. The fraction here is taken **after** intersecting the passing sets of all completions.

## How large a family can remain?

For each $i$ cover the possible vectors $u_i\odot r$ up to sign by $N_i$ centers of norm at most one, within $\ell_1$ distance $b$. Then
$$
 B\le b+\sqrt{2\ln(2\textstyle\sum_i N_i)}
$$
by the triangle inequality and the usual exponential bound for signed sums at the centers. Both $b$ and the logarithm of the catalogue size may be polylogarithmic. This can permit many more rows than can be recovered separately from a few common products.

For instance take a public order-$d$ Walsh table, allow up to $k=\lfloor\sqrt d\,\ln d\rfloor$ unknown column negations and take a single flat input. For large $d$, all $\binom dk$ changes with exactly $k$ negations give different first rows even up to sign. Yet $B\le 2k/\sqrt d+\sqrt{2\ln(2d)}$. No fixed mask works. At the all-positive row align the orientation of the mask to have nonnegative sum. If it passes initially, there are at least $(d-\lambda\sqrt d)/2$ negative positions, and flipping $k$ of them violates the bound. Here reading the first row already learns the table. The example illustrates the criterion only.

The product assumption matters. Allow instead up to $k$ changes in a single unknown row, dropping the Hadamard promise. The same bound on $B$ holds. On the Walsh transcript a valid selector must read $\Omega(d^2)$ entries by the [one-row argument](../kh-sprint-2026-12-19/h1/scope.md#why-a-raw-list-of-signs-is-different). Even computing $A\mathbf1$ needs every entry there, since one unseen change affects the result.

Conversely a low minimum does not bound $B$. Take the [unknown Walsh pairs](pairs.md) with identity prefix order, every orientation free, a flat input and $d=2n$ with $n$ a power of four. Use identical signs in a pair and a Walsh mask of peak $\sqrt n$ on the $n$ prefixes, for instance the tensor of $(1,1,1,-1)$. The normalized peak is $\sqrt2$. On random signs an odd row can instead align all pair differences, of expected absolute size one per pair. Thus $B\ge n/\sqrt d=\sqrt d/2$. With no probes on unrestricted sign Hadamards the row set contains the entire sign cube by column negations and $B=\max_i\|u_i\|_1$.

One small test takes $d=8$. For each of the 256 masks compute the largest absolute Walsh sum over all 16 pair orders. Before normalization the minimum is 4 and the mean is $43/8$. Equivalently, compare the largest absolute four-point Walsh sum of the pair sums with the sum of absolute pair differences, taking the larger. The two calculations must agree mask by mask.

## Directions for all surviving rows

Use $L=\lceil\ln(128md)\rceil$. Suppose for each of $2m$ labels $a=(i,\sigma)$ we have vectors $U_a,V_a$ with $|U_{aj}|+|V_{aj}|\le |u_{ij}|$. Consider
$$
 \mathcal T=\{U_a+V_a\odot r:a=(i,\sigma),\ r\in\pm R_\tau\}
            \ \cup\ \{e_1,\ldots,e_d,0\}.
$$
For $0<\beta<1/2$ we can find
$g=O((1+B)^2 L/\beta^2)$ real directions $v_l$ with
$$
 \frac1g\sum_l(v_l\cdot x)^2\le\|x\|^2+\beta
 \quad(x\in\mathcal T),\qquad
 \frac1g\sum_l v_{lj}^2\ge1-\beta\quad(j\le d).                 \tag{2}
$$
Only the coordinates require a lower bound. The direction list depends on the labels and the transcript. It requires no additional reads.

Here is the Gaussian comparison used to prove this. On a finite index set, if centered Gaussian families $X,Y$ have
$\mathbb E(X_i-X_j)^2\le\mathbb E(Y_i-Y_j)^2$ for all $i,j$, then $\mathbb E\max_i(X_i+c_i)\le\mathbb E\max_i(Y_i+c_i)$ for any fixed offsets. To see this take independent copies and apply $f(z)=b^{-1}\ln\sum_i\exp(b(z_i+c_i))$ to $\sqrt{1-t}X+\sqrt tY$. The derivative of its expectation on $(0,1)$ is
$$
 \frac b4\mathbb E\sum_{i,j}p_i p_j
 \big(\mathbb E(Y_i-Y_j)^2-\mathbb E(X_i-X_j)^2\big),
$$
where $p_i$ are the normalized exponential weights. Indeed differentiating and integrating each underlying standard normal by parts gives half the covariance difference paired with the Hessian $b(\operatorname{diag}p-pp^\top)$. This derivative is nonnegative. Use continuity at the endpoints and send $b$ to infinity.

Keep labels on $\mathcal T$, one extra label per coordinate and one for zero. Assign $b_x=u_i\odot r$ to the corresponding ordinary vector and $b_x=0$ to the extras. Let $a_x$ denote its label. For the same label $\|x-y\|\le\|b_x-b_y\|$. For different labels $\|x-y\|\le2$. Let $G$ be a $g\times d$ matrix of independent standard normal entries and $h,z,w$ independent standard normal vectors of the indicated dimensions. Compare the two families indexed by $x$ and unit vectors $v\in\mathbb R^g$,
$$
 X_{x,v}=v^\top G x,\qquad
 Y_{x,v}=\|x\|\,v^\top h+z\cdot b_x+2w_{a_x}.
$$
The increment variance of $X$ for $(x,v),(y,v')$ is
$\|x-y\|^2+2(1-v\cdot v')x\cdot y$. The last two terms of $Y$ cover the first summand, and the first term covers the second by Cauchy. Apply comparison with offset $-\sqrt g\|x\|$ on increasing finite nets of the sphere and take the limit. The maxima are dominated by integrable sums of absolute Gaussian entries. This gives
$$
 \mathbb E\max_x(\|Gx\|-\sqrt g\|x\|)
 \le \sqrt2+\mathbb E\max_{i,r}|z\cdot(u_i\odot r)|
           +2\sqrt{2\ln(2m+d+1)}.                              \tag{3}
$$
Here $\mathbb E|\|h\|-\sqrt g|\le\mathbb E|\|h\|^2-g|/\sqrt g\le\sqrt2$. Conditional on the absolute values of $z$, the middle expectation over its signs is at most $B\max_j|z_j|$. Dividing by that maximum gives coordinate multipliers in $[0,1]$. Each can be realized as the mean of an independent extra sign. Jensen and invariance of fair signs give the claim. Hence (3) is $O((1+B)\sqrt L)$ by the Gaussian exponential bound.

Include zero so the maximum on the left is nonnegative. Taking $g=\lceil C_0(1+B)^2 L/\beta^2\rceil$ for a sufficiently large absolute $C_0$ makes this maximum below $\beta\sqrt g/8$ with probability at least $3/4$ by Markov. Squaring gives the upper bound in (2) with slack. At each coordinate the lower tail below $(1-\beta/2)g$ for $\|Ge_j\|^2$ has probability at most $\exp(-g\beta^2/16)$ by applying Markov to $\exp(-\beta\|Ge_j\|^2/4)$ and using $\ln(1+x)\ge x-x^2/2$. The union over $d$ coordinates costs less than $1/4$. A rational list satisfying (2) strictly therefore exists and exhaustive enumeration finds one. One may take $C_0=2^{20}$ in these estimates.

## Spending the products

Use the relative steps and survival score of the [contrast walk](../kh-sprint-2026-12-19/h1/contrast.md#rounding-with-relative-steps). We skip its quadratic comparison and give the averaged error estimate since it affects the exponent of $1+B$ in (1). Put
$$
 M=2md,\quad C=\lceil e^4\lambda\rceil,\quad
 \beta=(10^8 L C^2)^{-1},\quad D=2C\sqrt g,\quad
 h=(10^8 L C^2 D)^{-1},\quad T=\lceil128L/h^2\rceil .
$$
Take $s=0$ initially, let $t_{ij}=\tanh(\lambda u_{ij})$ when $|\lambda u_{ij}|<2$ and zero otherwise, and for $r=(i,p,\sigma)$ set
$$
 W_r=\prod_j(1+\sigma A_{pj}t_{ij}s_j),\qquad
 F=M^{-1}\sum_r W_r,\qquad
 J_n=(1-h^2/8)^{-n}\frac1{10d}\sum_j\sqrt{1-s_j^2}.
$$
At each state write $\delta_j=1-s_j^2$ and, for one test, let
$$
 c_j=\frac{\sigma A_{pj}t_{ij}\delta_j}{1+\sigma A_{pj}t_{ij}s_j}.
$$
Evaluating $c_j/C$ at both table signs gives the required affine forms for (2), since $|c_j|\le C|u_{ij}|$ by $1-\tanh 2\ge e^{-4}$. Find a fresh list for the current state using the original $R_\tau$.

Propose $s'_j=s_j+b h\delta_j v_{lj}$ for all $l$ and both signs $b$. Equation (2) gives $|v_{lj}|\le\sqrt{2g}$, so all states remain strictly interior by $h|v_{lj}|<1/8$. Put $Z_l=\sum c_jv_{lj}$, $R_l=\sum c_j^2v_{lj}^2$, and use a bar for an average over $l$. Then
$$
 Z_l^2,R_l\le D^2,\qquad
 \overline{Z_l^2},\overline{R_l}\le 2C^2,\qquad
 \overline{Z_l^2-R_l}\le 2\beta C^2 .
$$
Use $\ln(1+y)\le y-y^2/2+|y|^3$ for $|y|\le1/2$ and $\cosh x\le e^{x^2/2}$. Averaging the multiplier of $W_r$ over $b$ gives
$$
 \mathbb E_b\prod_j(1+b h c_jv_{lj})
 \le \exp(t_l),\qquad t_l=h^2(Z_l^2-R_l)/2+h^3D R_l .
$$
Here $|t_l|\le h^2(Z_l^2+R_l)<1/2$. Thus $e^{t_l}\le1+t_l+t_l^2$ and $\overline{t_l^2}\le8h^4D^2C^2\le h^3DC^2$. The average growth factor of $F$ is at most
$$
 1+h^2(\beta C^2+3hDC^2)=1+4\cdot10^{-8}h^2/L .
$$
For $\phi(s)=\sqrt{1-s^2}$, along each proposed segment $1-x^2\le(5/4)\delta_j$, so $\phi''(x)\le-1/(2\delta_j^{3/2})$. Averaging the two signs decreases $\phi(s_j)$ by at least $h^2 v_{lj}^2\phi(s_j)/4$. The coordinate lower bound makes $J_{n+1}$ no larger on average than $J_n$.

To choose a proposal, pair the orientations. Their mean is
$$
 \prod_j\sqrt{1-t_{ij}^2(s'_j)^2}\ \cosh\left(\sum_j A_{pj}\operatorname{atanh}(t_{ij}s'_j)\right).
$$
Round the coefficients inside the sum to denominator $P=\lceil10^7 Ld/h^2\rceil$. Their magnitudes are at most two. One forward integer product per input evaluates all these rounded arguments. Since $|(\ln\cosh)'|\le1$, the estimate of $F+J_{n+1}$ is within a factor $e^{d/P}$ in either direction. Choose a minimum estimate. Every completion consistent with the returned products follows the same choices.

Starting at $1.1$, the combined score is at most
$1.1\exp(T(4\cdot10^{-8}h^2/L+2d/P))<1.2$ throughout. Finally $\max\delta_j\le(12d)^2 e^{-32L}$. Rounding to the nearest signs multiplies each $W_r$ by at most $\exp(C\sqrt d\max\delta_j)<1.01$ by the derivative of its logarithm. Every final $W_r<1.3M<4md$. For either sign orientation, the exponential of each signed term $y=\lambda\sigma A_{pj}u_{ij}s_j$ is bounded by $e^{y^2/2}(1+\sigma A_{pj}t_{ij}s_j)$, using $\cosh y\le e^{y^2/2}$ for retained entries and $y\le y^2/2$ otherwise. Multiplying gives the required peak. All-zero inputs pass without tests.

Since $B\le\sqrt d$, the numerator bound $2P+1$ is polynomial in $d$. The number of products is at most $2mgT$ with $T=\widetilde O(g)$, proving (1). This use of products differs from [estimating a general quadratic in one batch](../h-geometry/rowwise.md). The direction search exploits a property of the entire surviving family and each new list can use earlier product replies.

## Boundary of an orthogonality-only argument

Even with arbitrary real query vectors, exact products in both orientations can take many calls if one drops the sign constraint. Count each vector separately, allowing full adaptivity. The obstruction persists for orthogonal matrices arbitrarily close in operator norm to a public Walsh matrix.

First let $Q$ be an unknown real orthogonal matrix of order $t$. Consider any deterministic rule returning a sign vector $s$ using at most $q$ adaptive product calls of either orientation. If $k=q+1\le t$, some transcript has a compatible $Q$ with
$$
 \|Qs\|_\infty\ge\sqrt{(t-k)/k}.                               \tag{4}
$$
Reserve any $k$ coordinate positions in each space. Maintain a partial isometry on matched orthonormal lists, initially empty. In a forward call subtract the projection of the input onto the known domain. If the residual is nonzero, append its unit direction paired with a unit output on the reserved positions perpendicular to all earlier output directions. Fewer than $k$ linear constraints permit this. Answer by linearity. For a transpose call interchange domain and range. Finally append a forward call on $s$ and extend to an orthogonal map on the remaining complements. Domain directions added by transpose calls are supported on the reserved positions, so their total squared projection on $s$ is at most $k$. The forward directions carry at least $t-k$ units of squared norm to the $k$ reserved output coordinates. The two output components are orthogonal, and restricting both to those coordinates preserves their orthogonality because the forward component vanishes elsewhere. This proves (4).

Take $t$ a power of two, $W$ normalized Walsh of order $t$, $d=2t$, $0<\epsilon<1$ and $c=\sqrt{1-\epsilon^2}$. Use
$$
 H=\frac1{\sqrt2}\begin{pmatrix} I&I\\ I&-I\end{pmatrix}
   \begin{pmatrix} cW&\epsilon W Q^\top W\\ -\epsilon Q& cW\end{pmatrix}.
$$
The second factor is orthogonal by block multiplication. At $\epsilon=0$ this is normalized Walsh, and the distance in operator norm is at most $1-c+\epsilon\le2\epsilon$. A product with either $H$ or $H^\top$ costs at most two products with $Q,Q^\top$. Take two bank rows $(\mathbf1,\mathbf1)$ and $(\mathbf1,-\mathbf1)$. A successful shared mask $(s,s')$ must have
$$
 \epsilon\|Qs\|_\infty/\sqrt2\le\sqrt{2\ln(8d)}
$$
by averaging the two signed outputs and then differencing their two halves. Applying (4) forces $2q_H+1\ge t\epsilon^2/(4\ln(8d)+\epsilon^2)$ for $q_H$ calls on $H$, also automatic when $2q_H+1>t$. For $\epsilon=1/\ln(8d)$ this costs $\Omega(d/\ln^3 d)$ calls. Independent signs still meet the target with positive probability by the ordinary exponential bound since every row has norm one and both inputs are flat in magnitude.

As a small check, with no calls in (4) the output direction can be a single coordinate and the peak is $\sqrt t$. For $t=256$ and $\epsilon=1/2$, the induced necessary peak $\epsilon\sqrt{t/2}=\sqrt{32}$ already exceeds $\sqrt{2\ln(4096)}$. The construction allows entries of different magnitudes and no access besides the two product oracles. It gives no lower bound for sign Hadamards or for scalar-entry trees. A full converse still has to exploit information specific to the raw promise or to the scalar trees themselves.
