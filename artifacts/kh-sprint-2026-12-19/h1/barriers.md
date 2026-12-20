# One batch of $O(1+K^2)$ probes inside diffuse missing entries

The [known-erasure decoder](spectral.md) can drop the logarithmic factor in its probe count. The complement is given, the unknown cells $E$ number $Kd$ and the product of their row and column degrees is at most $d/100$ at every missing cell. These are additional probes **inside** $E$. The computation is polynomial in $d$ in the exact-real model. Reading a dense complement can cost $\Theta(d^2)$ on its own.

This is a weighted-barrier replacement for the sampling lemma only. It uses the method of [Batson, Spielman and Srivastava](https://arxiv.org/abs/0808.0163), with the trace dependence of [Cohen, Nelson and Woodruff](https://arxiv.org/abs/1507.02268) and an update that handles an arbitrary positive semidefinite summand as a unit. Keeping the whole summand matters because one probe must handle both the linear and nonlinear estimates of the same output cell. The argument below gives every inequality needed here.

## Additive approximation

Let $M_i\succeq0$ be given real symmetric matrices of the same order with sum $H$, $\|H\|\le16$ in operator norm, and $W=\operatorname{tr}H$. For $0<\epsilon\le1$ we deterministically find nonnegative weights with at most $\lceil256 W/\epsilon^2\rceil$ nonzero entries such that
$$
\left\|\sum_i w_iM_i-H\right\|\le\epsilon.
$$
Use zero weights if $W=0$. Otherwise set $\eta=\epsilon/32$, $c=\eta/4$ and $T=\lceil 2W/(c\epsilon)\rceil$. Use the barriers
$$
U_t=(W/c)I+t(1+\eta)H,\qquad
L_t=-(W/c)I+t(1-\eta)H.
$$
Start at $A_0=0$ and at every step add a positive multiple of one $M_i$. Maintain positive definite gaps $U_t-A_t$ and $A_t-L_t$, each with potential $\operatorname{tr}(H\,\mathrm{gap}^{-1})\le c$. Both start at equality, even for singular $H$.

First advance both barriers one step with $A=A_t$ fixed. Write $G_u=(U_{t+1}-A)^{-1}$ and $G_l=(A-L_{t+1})^{-1}$. Define $\Delta_u$ as the drop in upper potential and $\Delta_l$ as the rise in lower potential in this advance. Both are strictly positive. Indeed for either old gap $B$, let $x_j\ge0$ be the eigenvalues of $B^{-1/2}HB^{-1/2}$. Their sum is the old potential, at most $c$, with at least one nonzero. The new potential is $\sum_j x_j/(1+a x_j)$ for $a=1+\eta$ above and $a=-(1-\eta)$ below. All denominators are positive, so the new gaps remain positive definite. The changes have magnitude $\sum_j |a|x_j^2/(1+a x_j)$.

For each summand set
$$
u_i=\operatorname{tr}(M_iG_u)+
 \frac{\operatorname{tr}(H G_u M_i G_u)}{\Delta_u},\qquad
l_i=\frac{\operatorname{tr}(H G_l M_i G_l)}{\Delta_l}-
 \operatorname{tr}(M_iG_l).
$$
Summing uses $\sum_i M_i=H$. In the fractions the summed numerator equals $\sum_j x_j^2/(1+a x_j)^2$ in the corresponding old-gap coordinates. Comparing to the changes gives
$$
\sum_i u_i\le c+\frac1{1+\eta}
<\frac1{1-\eta}-\frac c{1-(1-\eta)c}
\le\sum_i l_i .
$$
The strict inequality holds since the difference of the reciprocals is at least $2\eta$ and the two potential costs sum to less than $3c$. Choose the first $i$ with $u_i<l_i$ and take $1/w=(u_i+l_i)/2$.

For clarity, if $G$ is either new inverse gap, let $X=G^{1/2}M_iG^{1/2}$ and $z=\operatorname{tr}X$. Its eigenvalues lie in $[0,z]$. On adding $wM_i$ to $A$, the upper gap stays positive since $wz<1$ there. For the upper potential the rise is at most
$$
\frac{\operatorname{tr}(H G_u M_i G_u)}{1/w-\operatorname{tr}(M_iG_u)}
\le\Delta_u.
$$
This follows by applying $(1-wx)^{-1}-1\le wx/(1-wz)$ to each eigenvalue and taking the trace against $G_u^{1/2} H G_u^{1/2}\succeq0$. For the lower potential, $1-(1+wx)^{-1}\ge wx/(1+wz)$ gives a drop at least
$$
\frac{\operatorname{tr}(H G_l M_i G_l)}{1/w+\operatorname{tr}(M_iG_l)}
\ge\Delta_l.
$$
Thus both potentials return to at most their original values.

After $T$ updates combine repeated coefficients and divide them by $T$. The barriers show that $\|A_T/T-H\|\le W/(cT)+\eta\|H\|\le\epsilon$. In the algorithm only arithmetic, comparison and inverses of positive definite matrices were needed. The roots and eigenvalues appeared solely in the proof. The work is polynomial in the input dimensions and $1/\epsilon$ since $W\le16\dim H$.

## Application and scope

Use the block summands $M_\alpha$ of [the decoder](spectral.md#reading-the-probes-and-decoding) and $\epsilon=1/100$. Its bound $W=O(1+K^2)$ and the joint approximation give the same normal-equation contraction with $O(1+K^2)$ observed signs, chosen before any of their replies. No part of the clipping or decoding changes. At most $Kd$ different signs can be queried. When $Kd<d$ uniqueness holds already by minimum distance. A missing full row violates the degree hypothesis. The argument does not settle [raw-table H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
