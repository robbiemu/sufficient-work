# A mask with one exact quadratic comparison and a logarithmic squared peak

The [scan direction](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree) preserves a weighted second moment exactly and gives a peak of order $\log^5(2md)$. Its outer walk improves the peak, but a particular energy comparison need not survive. We retain the comparison during the walk. The extra cost is to discount the growing **upper bounds** on the exponential weights, leaving the actual quadratic undiscounted. This gives $\Omega(d/\log d)$ exact input faces in the [two-half problem](halves.md) including the [repeated factors](frames.md).

## Guarantee and cost

Let $A$ be any raw order-$d$ sign matrix. Let $x_i$ be $m\ge1$ arbitrary real vectors. Let $z_i$ be $m$ possibly different integer vectors with polynomially bounded coordinates. Pad either list with zero vectors as needed. With signed real output weights $w_{ip}$ put
$$
 R=\sum_{ip}|w_{ip}|\|z_i\|_1^2,\qquad
 M=2md,\qquad P=2(1+2R/\delta)
$$
for $\delta>0$ with $R/\delta\le(2md)^{O(1)}$. Deterministically return one mask $s$ satisfying both
$$
 \begin{aligned}
 &\max_p |(A(x_i\odot s))_p|\le\lambda\|x_i\|,
       &&\lambda=\sqrt{2\ln(MP)},\\
 &\sum_{ip}w_{ip}\left((A(z_i\odot s))_p^2-\|z_i\|^2\right)<\delta .
 \end{aligned}                                                       \tag{1}
$$
At integer weights one can take $\delta=1$ for an exact nonpositive comparison when $R$ is polynomial. With $R>0$ the peak allowance in (1) exceeds the sharp HS threshold. The simultaneous conclusion uses this extra room.

Use the [scan's exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). The cost is $\widetilde O(d^2+md)$ on a dense table, or $\widetilde O(md)$ including setup if the [common subset queries](../kh-sprint-2026-12-19/h1/scan.md#1-common-subset-queries) are available for that cost. The latter case includes a supplied near-linear exact circuit and the scalar family in [the repeated-factor result](frames.md). We charge polylogarithmically many queries, with short addressing and the potentially long integer registers of the scan. This is an unconditional dense algorithm and a saving in several families. For $m=1$ on a general supplied Hadamard, it leaves the cost of obtaining these answers unresolved.

## Proof

Center the quadratic throughout the cube by
$$
 E(s)=\sum_{ip}w_{ip}
     \left((A(z_i\odot s))_p^2-\sum_j z_{ij}^2s_j^2\right).
$$
This is the conditional mean of the final excess if the signs are drawn independently with means $s_j$. In particular $E(0)=0$ and $|E(s)|\le R$. It is homogeneous of degree two. For a vector $\xi$ of signs on the live positions, zero on frozen positions,
$$
       \tfrac12\{E(s+h\xi)+E(s-h\xi)\}=E(s)+h^2E(\xi).                \tag{2}
$$

Use the [scan walk](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions) on $x$ with $\lambda$ from (1), $L=\lceil\ln(64MP)\rceil$ and otherwise unchanged definitions. To fix the scales, take
$$
 D=16\cdot10^4 L^5,\quad C=\lceil\lambda e^4\rceil,\quad B=2CD,\quad
 K=\lceil10^6 L B^3\rceil,\quad h=1/K,\quad T=128 L K^2.
$$

For each peak label $r=(i,p,\sigma)$ use the same clipped $\tanh$ coefficients with normalized input $u_i$, zero for a zero row, and the same upper weights $W_r$, initialized to $1/M$. The rounded live derivative $\hat c_r$ has denominator $d K^2$, norm at most $C$ and zero off the live set. The merge direction gives $|\hat c_r^\top\xi|\le CD$. Thus for $b=\pm1$ the scan's positive multiplier bound
$$
 G_r(b)=1+bh\hat c_r^\top\xi+
       \frac{h^2}2\left((\hat c_r^\top\xi)^2-\|\hat c_r\|^2\right)
         +12h^3B^3
$$
applies separately. It only uses the rounding, derivative and peak bounds. In particular it does not require that the old weighted peak sum by itself have nonpositive second order change.

Let $a=\delta/2$, $\rho=1+12h^3B^3$. At step $t$ choose the merge direction to satisfy
$$
 E(\xi)+\frac{a}{2\rho^{t+1}}\sum_r W_r
 \left((\hat c_r^\top\xi)^2-\|\hat c_r\|^2\right)\le0.                 \tag{3}
$$
Indeed append the $md$ extra rows $A[p,:]\odot z_i$ restricted to live inputs, scaled down by a common positive integer $Z_0\ge\max(1,\max_i\|z_i\|_1)$. Use the weights $Z_0^2 w_{ip}$ on these rows and $a C^2 W_r/(2\rho^{t+1})$ on $\hat c_r/C$. Clear the two polynomial denominators to their product. All rows have norm at most one, and both families have the required affine form with a common physical sign per cell.

In the merge proof the caps and the rough choice of relative signs are rowwise. The weights enter only in choosing between all these relative signs and their simultaneous reversal. The two weighted changes are opposites for **any signed weights**, so select the nonpositive one. No division by a total weight is needed. This proves (3), with the individual derivative bounds intact. The enlarged $L$ covers the at most $3md$ rows, with duplicate zero rows allowed for the label format. Padding all inputs by frozen zeros is harmless.

Update $W_r$ by $G_r(b)$ and take the better orientation for
$$
       E(s)+a\rho^{-t}\sum_r W_r
            +\frac{a(1-h^2)^{-t}}{10d}\sum_j(1-s_j^2).              \tag{4}
$$
Here the proposed values use $t+1$. The new quadratic is computable from the degree-one query on grid inputs, with the diagonal term summed directly. The survival term does not increase on average. The $12h^3B^3$ charge cancels exactly against the discount. The remaining average change in the first two terms is $h^2$ times the left side of (3), by (2). Thus (4) never exceeds $1.1a$.

It follows that
$$
   \sum_r W_r\le \rho^T(1.1+2R/\delta)<P,
   \qquad \rho^T\le \exp(128\cdot12\cdot10^{-6}).
$$
The grid freezes at each endpoint. Any surviving position at step $T$ would contribute at least $a\exp(128L)/(10dK)>a(1.1+2R/\delta)$ to the last term, since $\ln K\le32L$. This contradicts $E(s)\ge-R$. Hence $s$ is a sign mask. Its excess is at most $1.1a<\delta$, and the scan's final product bound yields
$$
 e^{\lambda \sigma (A(u_i\odot s))_p}
       \le e^{\lambda^2/2}M W_r<e^{\lambda^2/2}MP=e^{\lambda^2}.
$$

## From the comparison to faces

Given any two halves $J,R_0$ at order $d$, choose any subset of $J$ of size
$$
 \ell=\left\lfloor\frac d{4\ln(4d(1+2d^3))}\right\rfloor .
$$
Use its indicator for both banks, weights $1_{R_0}$ and $\delta=1$. The quadratic scale $R$ is at most $d^3$. Restrict the mask to this subset to get $v$. For $H=A/\sqrt d$ with $A$ Hadamard, the peak gives $\|Hv\|_\infty^2\le1/2$, while integrality gives $\|P_{R_0} Hv\|^2\le\ell/2$. Therefore $v^\top H^\top(I-2P_{R_0})Hv\ge0$ and there are $\ell$ tight inputs. For $\ell=0$ take a single live unit vector instead.

**Example.** At order four use Walsh, $x=z=(1,1,0,0)$ and give weight one to rows 0 and 2 in binary order. Equal live signs give two raw outputs of magnitude two on those rows. Opposite signs give two zeros there. The expectation is four. The comparison forces the latter choice while an ordinary peak check accepts both.

**Boundary.** The loss in this bound is visible even at $R/\delta$ growing polynomially. The possible negative quadratic lets the exponential sum reach order $R/\delta$. The displayed argument does not give the sharp HS constant together with the comparison. The [short-register recursive method](two-stage.md) avoids large registers for a different class.
