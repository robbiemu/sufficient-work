# Deterministic rounding for a shared disk or a smaller peak

Write $N=md$, $R^2=2\ln(4N)$. Use a raw order-$d$ sign table $A$ and nonzero inputs normalized to $u_i=x_i/\|x_i\|_2$. Omit zero inputs from the tests, keeping the original $N$. For sufficiently large $N$ there are deterministic algorithms for either of these guarantees.

* Choose two shared masks with $\sum_{a=1}^2(\sum_j A_{pj}u_{ij}s_j^{(a)})^2\le R^2$ for every $i,p$. If $d\ge8$ we can require the masks to differ even up to negation.
* Choose one shared mask with $(\sum_j A_{pj}u_{ij}s_j)^2\le 2\ln N-\ln\ln N$ for every $i,p$.

The cost of selection in the project's [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) is $\widetilde O(d^2+md)$ including raw access, or $P+\widetilde O(S+md)$ for a supplied linear circuit of size $S$ and setup cost $P$ as in [the circuit construction](../kh-sprint-2026-12-19/h1/circuit.md). No orthogonality of $A$ is used. This is an asymptotic arithmetic result. It does not provide a practical bit budget or reduce general raw access to $\widetilde O(md)$. The algorithms need only signs as their outputs.

The idea is to preserve the Gaussian **tail prefactor** in [the circle argument](disks.md). A single exponential loses it. We multiply the exponential by a periodic approximation of a truncated decaying function. Its Fourier modes admit a common rounding walk. The estimator stays positive even when individual modes cancel.

## Scalar tests

Let $L=\lceil\ln(4N)\rceil$. For a pair take $K$ the least power of two at least $L^2$, and the $K$ directions evenly spaced on the circle. A point of length at least $R$ has projection at least $t=\sqrt{R^2-1}$ on a fraction at least $\arcsin(1/R)/\pi-1/K\ge q=1/(4R)$ of them for large $N$. For one mask take the two directions $\pm1$, $K=2$, $q=1/2$ and $t=\sqrt{2\ln N-\ln\ln N}$.

Each scalar test is $S=\sum_{j=1}^{D} a_j \xi_j$ where $D=2d$ or $d$ and $\xi$ is the list of unknown signs. Its coefficients are products of a direction coordinate, $u_{ij}$ and $A_{pj}$, reusing the same physical column for the two masks. Thus $\|a\|_2=1$. The absolute values are independent of $p$.

Write $v=t(S-t)$, take period $P_0=L^2$ and $\eta=L^{-2}$. Round the intercept $-t^2+\eta$ and each $ta_j$ to the nearest multiple of $P_0/M_0$, with $M_0$ the first power of two at least $100dP_0/\eta$. Round symmetrically, resolving ties away from zero. The resulting variable
$$
 V=b_0+\sum_{j=1}^{D}b_j\xi_j
$$
satisfies $|V-v-\eta|\le\eta/2$ everywhere, $b_0=-t^2+O(\eta)$ and $\sum b_j^2=t^2+o(1)$, since the coefficient error in norm is $O(\eta/\sqrt d)$. All the rounded values can be found by comparisons on polynomial-size index ranges. For fixed input and direction the $b_j$ remain a known vector times the row signs of $A$.

## A nonnegative majorant

On $[-P_0/2,P_0/2]$ define a periodic function $\psi$ as follows.

* Use zero below $-1/100$, then $1+100x$ from $-1/100$ to zero.
* For $0\le x\le P_0/2$ use $e^{-x}\min(1,P_0/2-x)$.

Let $B$ be the least power of two at least $P_0 L^4$. Average the values at $x_r=P_0r/(2B)$, $0\le r<2B$, against the translated Fejér kernel. Add a floor of $3\eta$ to the resulting polynomial, giving
$$
 h(x)=3\eta+\frac1{2B}\sum_r\psi(x_r)
 \frac1B\left|\sum_{l=0}^{B-1}e^{2\pi\mathrm i l(x-x_r)/P_0}\right|^2
 =\sum_{|l|<B}c_l e^{\mathrm i\omega_l x},\qquad \omega_l=2\pi l/P_0 .
$$
The kernel weights are nonnegative and sum to one by discrete orthogonality. The uniform approximation error before adding $3\eta$ is $O(P_0\ln(2B)/B)\le\eta$ for large $N$. Indeed at angular distance $\theta\in[-\pi,\pi]$ the kernel is bounded by $\min(B,\pi^2/(B\theta^2))$. Grouping grid points by successive distances of $\pi/B$ gives a constant number in each ring, weight $O((1+j)^{-2})$ in ring $j$, and function difference $O((j+1)P_0/B)$ by the absolute Lipschitz constant. Also $\sum_l|c_l|=O(B)$.

In particular $h\ge\eta$ and $e^V h(V)\ge1$ when $S\ge t$. For the latter, $V\ge0$ then. Up to $P_0/2-1$ use $h(V)\ge e^{-V}$. Above that point use the floor, including on all subsequent periods.

Give $\xi_j$ independent biases $z_j=\mathbb E\xi_j$, initially zero. Set
$$
 F(z)=\mathbb E_z e^V h(V),\qquad H(z)=\mathbb E_z e^V .
$$
These are per-test quantities. We always have $F\ge\eta H$. Initially $H\le e^{-t^2/2+o(1)}$ and $\mathbb E_0 e^{2V}\le e^{o(1)}$ by $\cosh x\le e^{x^2/2}$. The contribution to $\mathbb E_0 e^V\psi(V)$ outside the central period is at most $O(e^{-P_0/2})$ using the latter moment on the positive side. On the central period $e^V\psi(V)\le 1_{\{V\ge-1/100\}}$. By [Pinelis, Theorem 1.1](https://emis.de/ft/42952#page=3), applied to the original unit coefficients as in [disks.md](disks.md),
$$
 F(0)\le\Pr_0\{S\ge t-(1/100+2\eta)/t\}+4\eta H(0)+O(e^{-P_0/2})
 \le (e^{1/100}+o(1))\frac{e^{-t^2/2}}{t\sqrt{2\pi}} .
$$
Hence the sum $\mathcal F=\sum_{i,p,l'}F_{ip l'}/(Kq)$ over direction indices $l'$ starts at most $e^{1/100}\sqrt{e/(2\pi)}+o(1)<0.67$ for a pair and $e^{1/100}/\sqrt\pi+o(1)<0.58$ for a single mask. At a sign vertex, any peak violation gives $\mathcal F\ge1$.

For a pair with $d\ge8$ add the probability $J$ that the first eight coordinates agree or all disagree,
$$
 J(z)=2^{-8}\left[\prod_{j=1}^8(1+z_jz_{j+d})+\prod_{j=1}^8(1-z_jz_{j+d})\right].
$$
This starts at $1/128$. Set $J=0$ otherwise. All objectives so far are expectations of nonnegative functions on sign vertices.

## Directions at each step

The biases stay strictly inside $(-1,1)$. For one test and one frequency suppress $l$ and put
$$
 m_j=\cosh b_j+z_j\sinh b_j,\qquad
 T_j=\frac{\cosh((1+\mathrm i\omega)b_j)+z_j\sinh((1+\mathrm i\omega)b_j)}{m_j},
 \qquad
 D_j=\frac{(1-z_j^2)\sinh((1+\mathrm i\omega)b_j)}{m_j}.
$$
Here $H=e^{b_0}\prod_j m_j$. A proposed move $z'_j=z_j+\rho(1-z_j^2)w_j$ changes the contribution of this mode to
$$
 c_l H e^{\mathrm i\omega b_0} \prod_j(T_j+\rho w_jD_j). \tag{1}
$$
We have $|T_j|\le1$ by a positive weighted average of phases. Also $|D_j|\le2$ since $m_j\ge(1-|z_j|)\cosh b_j$. For light coordinates $|b_j|\le L^{-8}$ we have $|T_j-1|=O(L^{-4})$ and $|D_j|\le C L^4|b_j|$, as $|\omega|=O(L^4)$. Let $a^*_j=D_j/T_j$ on light coordinates and zero elsewhere. There are $O(L^{17})$ heavy coordinates. Take $M=L^{24}$, larger than their number, $\sum|c_l|$, and the norm of the envelope of $a^*$ (maximum absolute coordinate over both possible table signs) for large $N$.

At the current $z$, request the second-moment guarantee
$$
 \left|\frac1g\sum_{\nu=1}^g(w_\nu\cdot a)^2-\|a\|_2^2\right|\le\epsilon=M^{-10} . \tag{2}
$$
Include all physical coordinate vectors. For each test and mode include the real and imaginary parts of $a^*$, its heavy coordinate unit vectors and all pairwise sums among this list, each divided by $2M$. Include the same pairwise tests on the up to 16 coordinates of $J$. Each requested row, apart from explicit coordinate tests, has entries affine in one physical table sign, with coefficient envelopes of norm at most one. This follows by taking half the sum and half the difference of the two possible values. The list of heavy indices is label-dependent but independent of $p$, so padding each label's list to a common bound by zeros is allowed.

Use [the signed permutation rotations](../kh-sprint-2026-12-19/h1/contrast.md#a-finite-list-of-directions-with-preserved-second-moments). For clarity, take $L'=L^2$, eventually larger than the logarithm of four times the number of requested rows even after adding the constant parts of all labels. Use $\Theta=4(L')^2/\epsilon$, and $g$ the first power of two at least $10^5\Theta^2$. For $D\le g$ use scaled coordinates $\sqrt g\,e_j$ followed by zero directions. Otherwise start at the identity padded to the next power of two. In paired blocks of $g$ outputs per half, mix the two halves by orthogonal rotations and retain the first half scaled by $\sqrt2$. For each requested vector write $e$ for total squared norm and $x$ for the difference of the two halves' energies summed over blocks. The new squared norm is $e+x$ after rotation. Require $|x|\le\epsilon/(4L')$ at each compression. Over at most $2L'$ stages this keeps $e\le2$ and proves (2) on multiplying the final $g$ outputs by $\sqrt g$.

Here are details of the choice to fix the accuracy needed. Write $u_i,v_i$ for the current halves in block pair $i$. With a common shift and Walsh sign modulation $P$ on $g$ slots and a common $\sigma=\pm1$, rotate the pair $(u_i,Pv_i)$ by angle with double-angle sine $\sigma q_0$, $q_0=1/(16\Theta)$, and cosine $r_0=\sqrt{1-q_0^2}$, then undo $P$ on the second output. This changes $x$ to $r_0x+\sigma q_0 y$, where $y=2\sum_i u_i^\top P v_i$ using the appropriate sign convention. Uniformly enumerating the $g^2$ choices gives $\mathbb E_P y^2\le e^2/g$ by character orthogonality and the triangle inequality in root mean square, and $|y|\le e$. Start $\theta=1/100$ and divide it by $r_0$ at each rotation until $\theta\ge\Theta$ after $T_0=\mathrm{poly}(L)$ steps. The mean of $\cosh(\theta x)$ over requested vectors grows on average over proposals by at most a factor $1+4\theta^2 q_0^2/g$ at the new $\theta$, since $|\theta q_0 y|\le1/4$. The product is at most $\exp(16\Theta^2/g)$ by geometric summation. Estimate each proposed mean to $1/(10^4 T_0)$ and take a minimum. The initial mean is at most $e^{0.02}$, so every selected mean is below $1.1$ and every proposed mean below two. Thus the final $|x|$ is at most $L'/\Theta$ as required.

## Bounding the drift

Put $W=\sqrt{2g}$. By (2), $|w_{\nu j}|\le W$ and $|a^*\cdot w_\nu|\le 2MW$. Polarize (2) to get average cross-product errors $O(M^2\epsilon)$ on the unscaled real vectors in each list. For a single direction $w=w_\nu$ consider the coefficient of $\rho^2$ in the product in (1).

* With two light indices it is $\big((a^*\cdot w)^2-\sum_j(a^*_j)^2 w_j^2\big)/2$ times $\prod_j T_j$. Its average has magnitude $O(M^2\epsilon)$ by polarization on real and imaginary parts and the coordinate tests.
* With one light index and a heavy $j$, it is $(a^*\cdot w)w_j D_j\prod_{k\ne j}T_k$. The diagonal target vanishes since $a^*_j=0$.
* With two heavy indices $j<k$ the term is $w_jw_kD_jD_k\prod_{a\ne j,k}T_a$, also with zero diagonal target.

Thus the averaged quadratic coefficient has magnitude $O(M^4\epsilon)$ even when some heavy $T_j$ vanish. To bound higher orders consider complex $|\rho|\le r=1/(100MW)$. The heavy product is at most $\exp(2MW|\rho|)$ in modulus. For the light terms factor out $T_j$ and use $|1+x|\le\exp(\operatorname{Re}x+|x|^2/2)$ to bound their product by $\exp(2MW|\rho|+M^2W^2|\rho|^2/2)$. In total the bound is below two. Cauchy's coefficient inequality bounds the tail of degree at least three at step size $\tau=r^3/M^{10}$ by $4(\tau/r)^3$.

Enumerate all $\nu$ and both proposals $\rho=\pm\tau$. They stay interior since $2\tau W<1$. Averaging cancels the first degree. Summing with $\sum_l|c_l|\le M$ in (1), the average increase of $F$ is at most
$$
 C H M(\tau^2 M^4\epsilon+(\tau/r)^3)\le C' \tau^2 M^{-5}H
 \le C'\tau^2 M^{-5} F/\eta .
$$
The polynomial $J$ is multilinear of degree at most 16 with bounded coefficients on a constant number of variables. Again the linear term cancels. Each distinct pair of coordinates has average cross product $O(M^2\epsilon)$ and the remaining contribution is $O((\tau W)^3)$. Its average increase is $O(\tau^2 M^{-5})$ in absolute value.

To drive every coordinate close to a sign, at step $s$ add
$$
 U_s(z)=\frac{(1-\tau^2/8)^{-s}}{20D}\sum_j\sqrt{1-z_j^2}.
$$
Indeed for $f(x)=\sqrt{1-x^2}$, $f''(x)=-(1-x^2)^{-3/2}$. Along an update of coordinate $j$, $1-x^2\le(1+2\tau W)(1-z_j^2)$ by the mean value theorem. Averaging over the two signs of the step therefore decreases $f(z_j)$ by at least $\tau^2 w_j^2 f(z_j)/4$. Averaging (2) on that coordinate makes $U_{s+1}$ at most $U_s$ in expectation.

Choose a proposal minimizing the estimated $\mathcal F+J+U_{s+1}$, evaluating each $F$ to relative error at most $\tau^3$ and the other terms exactly. The penalty from estimation is a factor at most $(1+\tau^3)/(1-\tau^3)$. Over $T=\lceil128L/\tau^2\rceil$ steps the total growth and additive errors are $o(1)$, since $L(M^{-5}/\eta+\tau)=o(1)$. More precisely apply the multiplicative bound $1+O(\tau^2 M^{-5}/\eta+\tau^3)$ to one plus the score. Starting below $0.74$, the score stays below $0.85$ for sufficiently large $N$. At termination
$$
 \sum_j\sqrt{1-z_j^2}\le 17D e^{-16L}.
$$
The coordinatewise nearest vertex has probability at least $1-\sum_j(1-|z_j|)/2=1-o(1)$ under the final independent biases. If it violated any peak or the first-eight test, the expectation $\mathcal F+J$ would be at least $1-o(1)$. Output that vertex.

## Implementation in the stated arithmetic model

The [integer power-sum algorithm](../kh-sprint-2026-12-19/h1/powers.md#interface) and [its circuit form](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes) handle the following calls for all input and physical row pairs at once. Use an all-ones table and the sign table as the two channels. For two copies of a column, use a $2d$-square table formed by repeating both axes. Its transpose product adds the two incoming halves, applies $A^\top$, and duplicates the result. A single copy suffices in the scalar case. Keep zero padding for any omitted inputs so the label count is at least $m$, and pad to an even count if needed. The total number of labels before crossing with $p$ is $m\,\mathrm{poly}(L)$.

1. To obtain (2) the explicit additional coordinate tests cost $\widetilde O(d)$ per proposal, using the at most $2g$ current coefficients of each physical column. Carry all constant-part tests through the same transforms in $\widetilde O(md)$. For the others each output of a block is a linear combination of the input entries, each affine in the corresponding table sign. For a fixed slot within the output half, the blocks have disjoint supports. Absorb the transform coefficients into the two per-input arrays, use one listed subset per block, and call the degree-two sum of squares. Repeat for the $2g$ slots and take the signed difference. This needs only $O(D)$ listed positions per slot. At stage entry the coordinate tests bound each transform entry by $\sqrt2$ and rotations preserve this column norm bound. The test-row envelopes are at most one. Round the two input arrays on a common grid of mesh at most $N^{-30}$ by binary comparisons. Each block sum changes by $O(D N^{-30})$. With at most $D$ blocks and polynomially many slots in $L$, the exponent error is $O(N^{-26}\mathrm{poly}(L))$ even using the crude $O(D)$ bound on each exact sum. Since $\cosh$ changes relatively by at most $\exp(|\Delta|)-1$ for exponent change $\Delta$, the required additive accuracy follows from the proposal mean bound. These computations determine the choices of rotations. The selected transformations themselves are kept exact.
2. For each proposal, compute $\ln H=b_0+\sum_j\ln m_j$ and the light sum $\sum_{j\ \mathrm{light}}\log T_j$ using degree-one queries with the whole set of columns. The two possible values of each summand give the two affine channels. We have $|\ln m_j|\le |b_j|$. Use the principal expansion of $\log(1+x)$ at $x=T_j-1$, with $O(\log N)$ terms chosen for absolute error $N^{-40}$ or less since $|x|\le1/2$ eventually. Heavy factors can be obtained directly, using one degree-one call per heavy slot with a selector array supported at the corresponding label-dependent position, padding missing factors by one. Recovering the sign first permits exact evaluation. There are at most $M$ such slots. This avoids taking a logarithm near a zero.
3. The directions, Fourier coefficients and all phases of $b_j,b_0$ use roots of unity of power-of-two orders. Exact half-angle square roots starting at order four, followed by binary powering, suffice. Thus $\pi$ and trigonometric primitives need never be supplied. Hyperbolic expressions use real exponentials and those phases. Exponentiating a light sum uses real $\exp$ on the real part. For imaginary argument $y=O(N)$, halve to magnitude at most one, approximate the unit phase by a Taylor polynomial to error $N^{-40}$ and square back. The propagated error is at most $O(N^{-39})$, by telescoping $O(N)$ unit factors with initial modulus at most $1+N^{-40}$. All these series take $\mathrm{poly}(L)$ operations at each needed position.
4. With mesh $N^{-30}$ or finer of polynomial denominator in step 2, each sum has error $O(N^{-29})$. Exponentiation of $\ln H$ incurs that order of relative error. The light product has true modulus at most one, so its absolute error has that order too. Multiplying by the bounded heavy product and summing modes gives absolute error $O(M N^{-29})H$ after taking real parts. This is $o(\tau^3)F$ by the positive floor. There is no relative-accuracy assumption on a cancelling Fourier sum.

All query numerators are polynomially bounded in $N$, and the number of queries, steps and proposals is polynomial in $L$. This proves the operation counts, including setup. The result uses the very large exact registers of the scan method. It is a written construction with no claim that the packed implementation has been run.

## Boundary check

For one normalized input supported on a single coordinate, two masks have squared response exactly two on every row, regardless of all other entries. The argument also handles the opposite limit of many small coefficients where a single exponential is too loose. For the disk, the $Kq$ normalization costs order $R$ even when the angular grid is arbitrarily fine. Bounding each projected tail by $e^{-t^2/2}$ alone would leave an upper bound of order $R$ after summation. The factor $1/t$ is what pays for the directions. No analogous claim about seven masks is possible under [the same disk budget](disks.md#why-seven-can-exceed-the-budget).
