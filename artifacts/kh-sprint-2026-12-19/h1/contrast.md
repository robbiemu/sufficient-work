# One quadratic scalar test suffices for arbitrary H1

This is a conditional reduction in the raw one-sign probe and exact-real time model of the H1 scan. It applies to arbitrary supplied Hadamards. The only orthogonality used in the reduction is that of a separate, explicitly enumerable family of signed permutations. I do not know how to implement the remaining scalar test in near-linear time on an arbitrary supplied Hadamard.

## Test

On a raw order-$d$ sign Hadamard $A$, let $D$ partition the physical columns. On each $D$ take at most $g=\operatorname{polylog}(2d)$ pairs of affine forms $x_{Dk},y_{Dk}$ in the signs on $D$. Let
$$
 z_p=\sum_{D,k} x_{Dk}(A_{p,D})y_{Dk}(A_{p,D}),\qquad
 S=\frac{c}{d}\sum_p\cosh z_p .
$$
The coefficients have magnitude $\operatorname{polylog}(2d)$. On every supplied row,
$$
 \sum_{D,k} (x_{Dk}^2+y_{Dk}^2)\le\operatorname{polylog}(2d),
 \qquad |z_p|\le 32\ln(2d).
$$
Take $(2d)^{-32}\le c\le 1$ and $S\le4$. A deterministic additive estimate to sufficiently small fixed inverse-polynomial accuracy in $\ln(2d)$, in time $d\operatorname{polylog}(2d)$ including setup, suffices for H1. Every call in the proof has $S\le 3$. A gap bit separating $S\le1$ from $1+\epsilon\le S\le4$ also works at such an inverse-polynomial gap if the scalar range is extended as discussed below.

The test has only one label and only one real quadratic statistic. In the calls with nonlinear terms, the quadratic is the contrast between two equal-dimensional orthogonal projections of the same vector. Each pair can equivalently be specified by $u,v$ with contribution $u^2-v^2$, using $x=u+v$, $y=u-v$. There is no claim that a general product test reduces to this test. The construction replaces the signing algorithm requiring that product.

## Parameters

Use the mask target of the H1 record for $m\ge1$. For $m>d$ use the scan result. Assume henceforth $1\le m\le d$. Let
$$
 M=2md,\quad L=\lceil\ln(64M)\rceil,\quad
 \lambda=\sqrt{2\ln(4md)},\quad C=\lceil\lambda e^4\rceil,
 \quad \beta=(10^8 L C^2)^{-1},\quad \Theta=4L^2/\beta.
$$
Take $g$ the least power of two at least $10^5\Theta^2$. For $d\le 2g$ the scan suffices. Otherwise pad the ambient variable dimension to the next power of two $n$ by appending zeros, leaving the raw matrix unchanged.

## A finite list of directions with preserved second moments

Consider the $M$ rows $a_r$ indexed by $r=(i,p,\sigma)$ for $1\le i\le m$, $1\le p\le d$, $\sigma=\pm1$, of the form
$$
 a_{rj}=U_{i\sigma j}+V_{i\sigma j}A_{pj},
 \qquad \|\,|U_{i\sigma}|+|V_{i\sigma}|\,\|_2\le 1.
$$
Include as additional rows the $d$ physical coordinate vectors and the $2m$ vectors $U_{i\sigma}$. This list $\mathcal A$ has size $N=M+d+2m\le 3M$. The goal is to construct $g$ directions $v_l$ satisfying simultaneously
$$
 \left|\frac1g\sum_{l=1}^g (v_l\cdot a)^2-\|a\|_2^2\right|\le\beta
 \qquad (a\in\mathcal A). \tag{1}
$$

Start with the identity on the padded dimension, partitioned into consecutive blocks with $g$ output coordinates each. At a stage the current linear map $B$ has disjoint blocks, each mapping a group of physical positions (with possible padding) to $g$ outputs. Initially and after $j$ stages its output rows are orthogonal of squared norm $2^j$. Pair consecutive blocks, use an orthogonal transformation on each group of $2g$ outputs and retain the first $g$ multiplied by $\sqrt2$. This structure persists. There are at most $2L$ stages. For every $a\in\mathcal A$, at stage entry write $u_i,w_i$ for its two $g$-vectors per pair of blocks, dropping $a$ from the notation. Maintain
$$
 e=\sum_i (\|u_i\|^2+\|w_i\|^2)=\|Ba\|^2\le 2,
 \qquad z=\sum_i (\|u_i\|^2-\|w_i\|^2).
$$
The within-stage transformations preserve $e$. After retaining and rescaling the first outputs, the new squared norm is $e+z$. We will force $|z|\le\beta/(4L)$ by the end of the stage. This proves the stage-entry bound by induction and, at the last stage, (1) by taking $v_l$ to be $\sqrt g$ times row $l$ of the final map restricted to physical columns.

### Rotating the two halves

Index $g$ coordinates by $\mathbb F_2^{\log_2 g}$. Enumerate the $g^2$ signed permutations
$$
 P_{s,t}e_j=(-1)^{t\cdot j}e_{j+s}.
$$
For any fixed real vectors $x,y$, character orthogonality in $t$ and then averaging in $s$ give
$$
 \mathbb E_P (x^\top P y)^2=\|x\|^2\|y\|^2/g .
$$
The **same** $P$ is used on every pair of blocks. For $w=2\sum_i u_i^\top P w_i$, Cauchy gives $|w|\le e$. The triangle inequality in the RMS norm across $P$ gives
$$
 (\mathbb E_P w^2)^{1/2}\le 2\sum_i \|u_i\|\|w_i\|/\sqrt g\le e/\sqrt g .
$$

Put $q=1/(16\Theta)$, $r_0=\sqrt{1-q^2}$, $c_0=\sqrt{(1+r_0)/2}$ and $s_0=q/(2c_0)$. At one step choose $P$ as above and a common $b=\pm1$. Apply
$$
 (u_i,w_i)\longmapsto
 (c_0 u_i+b s_0 P w_i,\ c_0 w_i-b s_0 P^\top u_i).
$$
This is orthogonal and changes the contrast to $z'=r_0 z + b q w$. Define $\theta_0=1/100$, $\theta_t=\theta_{t-1}/r_0$. Stop at the first $T$ with $\theta_T\ge\Theta$. Then $\theta_T\le 2\Theta$ and $T\le 1+2q^{-2}\ln(100\Theta)$.

Use the score
$$
 F_t=N^{-1}\sum_{a\in\mathcal A}\cosh(\theta_t z_a).
$$
Initially $F_0\le\exp(.02)$. Each proposed exponential term is at most $e^{1/4}$ times its previous value since $\theta_t q|w|\le1/4$. Averaging over $b$ changes a row term by the multiplier $\cosh(\theta_t q w)\le1+\theta_t^2 q^2 w^2$. Thus
$$
 \mathbb E_{P,b} F_t\le (1+4\theta_t^2q^2/g)F_{t-1}.
$$
Evaluate all proposals to additive error $1/(10^4 T)$ and choose a smallest estimate. The total multiplicative growth is at most
$$
 \exp\left(4\sum_{t=1}^T \theta_t^2 q^2/g\right)
 \le\exp(4\theta_T^2/g)\le\exp(16\Theta^2/g)
$$
by geometric summation using $1-r_0^2=q^2$. The total additive losses before that multiplier are at most $.0002$. Consequently every chosen $F_t<1.1$ and every proposed one is below two, inductively. At termination $|z_a|\le \ln(4N)/\Theta\le L/\Theta=\beta/(4L)$ as required.

### Cost of these comparisons

The $d+2m$ auxiliary rows are explicit. Coordinate vectors use just the column norms in the two halves. Each $U$ uses the current block map directly. The total work per proposal is $O(md\,\mathrm{poly}(L))$ since each physical coordinate has at most $2g$ coefficients at this stage. One obtains the current block matrices by applying the same rotations to their output rows. Each initial padded position stays in exactly one current block. In particular, even a large block has only $2g$ active outputs.

For each of the $2m$ other labels, on each pair of blocks use the affine forms for the proposed $u_i,w_i$ applied to $a_r$, taking $x=\sqrt{\theta_t}(u_i+w_i)$ and $y=\sqrt{\theta_t}(u_i-w_i)$ componentwise. Then $\sum xy=\theta_t z'$ and $\sum(x^2+y^2)=2\theta_t e\le 8\Theta$. The coefficient bounds follow from $e\le2$ applied separately to the coordinate vectors and to $U_{i\sigma}$. Omit a pair only when both blocks are fully padded. Keep both output halves for a mixed pair. The exponent bound follows from $F_t\le 2$ on every proposal, hence $|\theta_t z'_a|\le\ln(4N)$. The score on these $2m$ labels alone is at most $2N/M\le6$ after normalization to a label average. The single-label estimation procedure below suffices.

## Rounding with relative steps

Normalize each nonzero bank row to $u_i$ of norm one, and use zero otherwise. Define
$$
 t_{ij}=\tanh(\lambda u_{ij})\mathbf 1_{|\lambda u_{ij}|<2},\qquad
 W_r(s)=\prod_j(1+\sigma A_{pj}t_{ij}s_j),\qquad
 F(s)=M^{-1}\sum_r W_r(s).
$$
As in the H1 product reduction take $s=0$ initially. This time keep every coordinate strictly interior. Put
$$
 B_*=4 C\sqrt g,\qquad h=(10^8 L B_*^3)^{-1},\qquad T_*=\lceil128L/h^2\rceil,
 \quad \delta_j=1-s_j^2.
$$
At a step construct (1) on
$$
 a_{rj}=\frac{\sigma A_{pj}t_{ij}\delta_j}{C(1+\sigma A_{pj}t_{ij}s_j)}.
$$
Evaluating at both signs gives the affine representation. The sum of absolute coefficients is the maximum magnitude of those two values, at most $|u_{ij}|$ since $1-\tanh2\ge e^{-4}$. Propose every direction and either sign
$$
 s'_j=s_j+b h\delta_j v_{lj},\qquad b=\pm1 .
$$
By (1) on coordinate vectors, $|v_{lj}|\le\sqrt{2g}$, so $|h v_{lj}|\le1/8$, ensuring $s'$ stays interior.

For fixed $r,l$ put $d_j=C a_{rj}$, $Z_l=\sum_j d_j v_{lj}$, $R_l=\sum_j d_j^2 v_{lj}^2$. Equation (1) gives $|Z_l|\le B_*$, $R_l\le B_*^2$ and
$$
 \frac1g\sum_l (Z_l^2-R_l)
 \le C^2\beta+\beta\sum_j d_j^2\le 2C^2\beta. \tag{2}
$$
The proposed multiplier of $W_r$ is
$$
 \prod_j (1+b h d_j v_{lj})
 \le 1+b h Z_l+h^2(Z_l^2-R_l)/2+10h^3B_*^3 .
$$
To check the Taylor bound set $f(x)=\sum_j\ln(1+x d_jv_{lj})$. On $|x|\le h$, use $|f'(x)|\le |Z_l|+h R_l/(1-hB_*)\le2B_*$, $|f''(x)|\le 2B_*^2$, $|f'''(x)|\le 4B_*^3$ and $e^{f(x)}\le e^{2h B_*}$. The third derivative of $e^f$ then has magnitude below $60 B_*^3$. Averaging (2) over signs and directions hence increases $F$ by at most the factor $1+h^2(C^2\beta+10 h B_*^3)$.

Use the additional survival score
$$
 G_t=(1-h^2/8)^{-t}\frac{1}{10d}\sum_j \sqrt{1-s_j^2}.
$$
For $\phi(s)=\sqrt{1-s^2}$ one has $\phi''(s)=-(1-s^2)^{-3/2}$. Along either proposed segment, $1-x^2\le(1+2h|v_{lj}|)\delta_j\le(5/4)\delta_j$. The second derivative is therefore at most $-1/(2\delta_j^{3/2})$. Taylor expansion and averaging over $b$ give
$$
 \mathbb E_b\phi(s'_j)\le\phi(s_j)(1-h^2 v_{lj}^2/4).
$$
Averaging over $l$ gives at most $(1-h^2/8)\phi(s_j)$ by the lower coordinate bound in (1). Thus $G_t$ does not increase on average.

Choose a minimum combined estimate $F+G$ with $F$ at additive error $h^3$. At every prefix the combined potential is at most
$$
 (1.1+2T_* h^3)\exp(T_* h^2(C^2\beta+10 h B_*^3))<1.2 .
$$
Every proposed $F$ is below two by the individual multiplier bound $e^{2hB_*}$. At termination
$$
 \max_j \delta_j\le (12d)^2 e^{-32L}.
$$
Round to nearest signs. Every multiplier from this rounding is at most $\exp(C\sqrt d\max_j\delta_j)<1.01$, using the bound $|\sigma A_{pj}t_{ij}/(1+\sigma A_{pj}t_{ij}s_j)|\le C |u_{ij}|$ and Cauchy. Thus every final $W_r<1.3M<4md$. For signs $s_j$,
$$
 e^{\lambda\sigma A_{pj}u_{ij}s_j}
 \le e^{\lambda^2 u_{ij}^2/2}(1+\sigma A_{pj}t_{ij}s_j)
$$
by the cosh bound on retained entries and $|z|\le z^2/2$ on discarded ones. Multiplying proves the required peak, including after restoring the original row norms.

The last scalar calls are simple. Pair opposite orientations at fixed label $i$ to obtain
$$
 c_i\cosh(\ell_i\cdot A_p),\qquad
 c_i=\prod_j\sqrt{1-t_{ij}^2s_j^2},\quad \ell_{ij}=\operatorname{atanh}(t_{ij}s_j).
$$
Use one whole-width block with $x=1$ and $y=\ell_i\cdot A_p$. We have $c_i\ge e^{-\lambda^2/2}=1/(4md)$, $|\ell_{ij}|\le\lambda |u_{ij}|$, and $|\ell_i\cdot A_p|\le\ln(2M/c_i)$ because each of the original proposed weights is at most $2M$. This verifies the form and exponent bounds.

## A single label and the gap bit

Each scalar call so far uses $a\in\{m,2m\}$ unknown label means $H_i\ge0$ whose average is at most six. Each $H_i$ has the form specified in the test before this additional scaling, with prefactor between $1/(4md)$ and one. Start at scale $s=1/(16a)$. Estimate $sH_i$ to additive accuracy $\nu\le1/10$. If the estimate reaches one or $s=1$, stop and return the estimate divided by $s$. Otherwise double $s$, capped at one. The first mean is at most $6/16$ and every subsequent one is below $2(1+\nu)<3$. At stopping, error is at most $\nu(1+2H_i)$, so the average absolute error is at most $13\nu$. A sufficiently small fixed inverse-polynomial $\nu$ in $\ln(2d)$ therefore suffices for all inner and outer comparisons. The initial prefactor lower bound follows from $m\le d$. All hyperbolic functions are implemented by the stated real exponentials and logarithms.

A bit separating $S\le1$ from $1+\epsilon\le S\le4$ with arbitrary bounded-time behavior between works with $\epsilon\le\nu/8$ and prefactor range $[(2d)^{-34},1/\epsilon]$. Maintain $0\le l\le S\le u\le4$. For width greater than $8\epsilon$, divide the prefactor by $t=(l+u)/2$. The new score is at most two. A high bit permits $l=t$, a low bit permits $u=\min(u,(1+\epsilon)t)$. After $k$ steps the width is at most $4\cdot2^{-k}+8\epsilon$, so stop also as soon as $4\cdot 2^{-k}\le 8\epsilon$ and take the midpoint.

There are $O(\mathrm{poly}(L))$ directions, stages, rotations, and proposals. All arithmetic apart from the scalar primitive costs $O(md\,\mathrm{poly}(L))$ including the formation of every oracle input and the explicit auxiliary rows. No raw entries are read for the walk itself outside the tests. The method needs no a priori fast transform for $A$.

## Example and boundary

At $g=2$, a single paired block with identical halves $u=w=(1,0)/\sqrt2$ has contrast zero. For the four signed permutations, $2u^\top P w$ is one for the two identity shifts and zero for the two nonzero shifts. Its second moment is $1/2$, attaining the variance estimate. With many identical blocks this equality persists after normalizing total energy to one. Independent choices by block are unnecessary. At $g=1$, the unscaled cross term for two equal scalars equals the full energy $e$, giving an actual contrast perturbation of magnitude $qe$. The large polylogarithmic rank and the repeated small rotations supply the variance margin.

The test still includes the hard linear half-indicator score by taking a single block, $x=1$, $y=(\lambda/\sqrt{d/2})\sum_{j\in S}A_{pj}$, and $c=\cosh(\lambda/\sqrt{d/2})^{-d/2}$. On its promised low and high cases, the mean and exponent bounds hold. Thus the adaptive and batch obstructions on that test continue to apply. This does not show H1 requires this oracle.

Run `python3 -B contrast_check.py` here. The [finite test](contrast_check.py) enumerates small signed permutations and applies rational rotations. It tests the norm and second-moment identities. It supplies no implementation of the quadratic test. See the [separate reduction to one product](single-product.md) and the [adaptive linear obstruction](scalar-adaptive.md).
