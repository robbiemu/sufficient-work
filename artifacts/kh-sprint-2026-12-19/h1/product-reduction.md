# A positive polynomial product oracle suffices for H1

This is a conditional reduction for any supplied sign table, including a raw Hadamard at $m=1$. It develops the [scalar reduction](score.md) and the [capped merge tree](scan.md). A new choice of cap makes the potential used to sign the siblings **multilinear** in their relative signs. Its scalar comparisons use no exponential of a nonlinear block statistic. The step controlling hash collisions uses increments small enough to compare all their costs with the weights at the start of one hash cycle.

## Primitive and scope

Use the exact arithmetic and one-sign access convention of the scan note. Let $M=2md$, $L=\lceil\ln(64M)\rceil$. An oracle takes $2m$ labels $i$ and an arbitrary common disjoint family of column blocks $B$. It estimates the scalar
$$
 Q=\frac1M\sum_{i,p} w_{ip}\prod_B (1+u_{ipB}^2+v_{ipB}^2).
$$
Here $p$ ranges over table rows and each $u,v$ is a real affine form in signs $A_{pj}$ on its block, specified by coefficients for the label and block. The weights are
$$
 w_{ip}=c\prod_j(1+b_{ij}A_{pj}),\qquad c>0,\quad |b_{ij}|<1.
$$
We need only these three cases.

* There are no block factors and $c=1$.
* All $b$ are zero. Both squares are allowed, with $c=\exp(-4L)3^{-\ell}$ at an integer $0\le\ell\le 2L$.
* The weights have $c=1$, and $v$ vanishes. The nonconstant weights are the same as in the first case.

The calls have $Q\le4$. Every individual term is between $\exp(-8L)$ and $4M$, and all form values **on the supplied rows** and all coefficients including intercepts are bounded by $\mathrm{poly}(L)$. A fixed inverse-polynomial additive tolerance in $L$ suffices. Each input uses $O(md)$ real numbers. If this oracle costs $O(md\,\mathrm{poly}(L))$ including setup for raw signs, then so does H1. All arithmetic and oracle calls below are charged. The reduction supplies no such raw implementation. The first case already includes the linear two-case gap test by using $b_{ij}=\pm\tanh(\lambda/\sqrt t)$ on the active set and zero elsewhere.

## The outer requirement

For completeness use the outer walk of the scalar H1 note. Normalize the bank to rows $u_i$ of norm one, leaving zero rows zero. In this section the notation $u_i$ denotes a bank row. Let
$$
 \lambda=\sqrt{2\ln(4md)},\qquad
 t_{ij}=\tanh(\lambda u_{ij})\,1_{\{|\lambda u_{ij}|<2\}},
 \qquad W_r=\prod_j(1+\sigma A_{pj} t_{ij}s_j)
$$
for $r=(i,p,\sigma)$ with $\sigma=\pm1$, and let $F=M^{-1}\sum_r W_r$. Treat $(i,\sigma)$ as one label. Start $s=0$, freeze endpoints of the cube and at each step move every live coordinate by $b h\xi_j$ for one $b=\pm1$ and chosen signs $\xi$. Put
$$
 \eta=1/(4L),\qquad D=16L/\eta,\qquad C=\lceil\lambda e^4\rceil,
 \quad B_*=2CD,\quad K=\lceil10^6 L B_*^3\rceil,\quad
 h=1/K,\quad T=128 L K^2.
$$
At a live coordinate set $c_{rj}=\sigma A_{pj} t_{ij}/(1+\sigma A_{pj}t_{ij}s_j)$ and elsewhere set it to zero. Then $a_{rj}=c_{rj}/C$ is affine in $A_{pj}$, with the sum of absolute constant and linear coefficients at most $|u_{ij}|$, by evaluating at both signs. This uses $1-\tanh2\ge e^{-4}$. Write $Z_r=\sum_j c_{rj}\xi_j$, $v_r=\sum_j c_{rj}^2$. We need a direction satisfying
$$
 |Z_r|\le B_*/2,\qquad
 \frac1M\sum_r W_r(Z_r^2-v_r)\le h C^2. \tag{1}
$$

Maintain $F+(1-h^2)^{-\mathrm{step}}\sum_j(1-s_j^2)/(10d)$ at most $1.5$. Its initial value is $1.1$. The survival term does not grow on average over $b$. Each proposed multiplier of $W_r$ is at most
$$
 1+b h Z_r+h^2(Z_r^2-v_r)/2+10h^3B_*^3.
$$
Indeed on $|z|\le h$ the first three derivatives of $\ln\prod_j(1+z c_{rj}\xi_j)$ are bounded by $2B_*,2B_*^2,4B_*^3$, using $v_r\le C^2$ and $hB_*\le 1/10$. This bounds the third derivative of the product by $60B_*^3$ and proves the displayed inequality by Taylor expansion. Thus by (1) the average growth is at most $16h^3B_*^3$. Each proposed $F$ is below four. Use the first oracle case at error $h^3$ to choose the lower estimated combined potential. The total growth is at most $18Th^3B_*^3<0.01$. This proves the invariant by induction.

Each $W_r$ in these calls is at most $4M$. Multiplication by the opposite orientation gives $\prod_j(1-t_{ij}^2s_j^2)\ge\exp(-\lambda^2)$, by $\cosh z\le\exp(z^2/2)$. Thus the log terms are at least $-3L$. A surviving coordinate after $T$ steps contributes at least $\exp(128L)/(10dK)>1.5$ since $\ln K\le32L$. Hence all coordinates are signs. Finally
$$
 \exp(\lambda\sigma A_{pj}u_{ij}s_j)
 \le \exp(\lambda^2u_{ij}^2/2)\,(1+\sigma A_{pj}t_{ij}s_j).
$$
Factor out the cosh for retained entries. On discarded ones use $|z|\le z^2/2$ for $|z|\ge2$. Since $W_r\le1.5M<4md$, multiplication proves $|\sum_j A_{pj}u_{ij}s_j|\le\lambda$, exactly the required peak after normalization.

## A logarithmic cap

At a fixed outer state, merge signed coordinates of $a$ in a balanced binary tree of height at most $2L$, padding by zeros. Begin with singleton signs $+1$. After $\ell$ levels write $y_{rB}$ for the current signed sums on blocks. Maintain
$$
 P_\ell=\frac{\exp(-4L)}{3^\ell M}
           \sum_r\prod_B(1+y_{rB}^2/\eta)\le1.
$$
It holds initially by $\sum_j a_{rj}^2\le1$. Thus for each $r$,
$$
 \Phi_r=\sum_B f(y_{rB})\le2,\qquad
 f(x)=\eta\ln(1+x^2/\eta).
$$
Indeed $\Phi_r\le\eta(4L+\ell\ln3+\ln M)<2$. The function $f(x)$ is at least $(\ln2)\min(x^2,\eta)$. As in the scan proof the excess $e(x)=\max(0,|x|-1)$ satisfies
$$
 e(x\pm y)\le e(x)+e(y)+(2/\eta)(f(x)+f(y)).
$$
When both magnitudes are at most $1/2$ the left side vanishes. Otherwise one cap exceeds $\eta/2$ and the excess can grow by at most one beyond the sum of the two preceding excesses. Summing over sibling pairs gives growth at most $4/\eta$ per level. Hence every current block and every proposed new block has magnitude at most $D$. For current blocks this implies the true energy bound
$$
 E_r=\sum_B y_{rB}^2\le R=4D^2/\eta
$$
using $\Phi_r\le2$.

At a given level let $x_{rk},y_{rk}$ be the two signed child sums of sibling pair $k$. For an interpolated vector $\tau\in[-1,1]^N$ of relative signs and $\rho=\pm1$ put
$$
 P^\rho(\tau)=\frac{\exp(-4L)}{3^\ell M}\sum_r
 \prod_k\left(1+\frac{x_{rk}^2+y_{rk}^2+2\rho\tau_k x_{rk} y_{rk}}{\eta}\right).
 \tag{2}
$$
The two square arguments for the oracle are $(x_{rk}+\rho\tau_k y_{rk})/\sqrt\eta$ and $\sqrt{1-\tau_k^2}\,y_{rk}/\sqrt\eta$, both affine on the joined block. Every factor is at least one. At zero each pair factor is bounded by the product of the two original factors. At signs, (2) is three times the next-level potential for the indicated orientation.

The next section deterministically rounds $\tau$ from zero to signs with $(P^+ +P^-)/2\le1.5$. Thus either global orientation gives $P_{\ell+1}\le1$. The minimum term in (2) including its scalar prefactor is at least $\exp(-4L-2L\ln3)>\exp(-8L)$.

## Hash rounding of the multilinear product

For each term of either orientation, changing coordinate $k$ by $z$ multiplies that factor by $1+z c_k$ for a signed ratio depending on the current state. Its absolute value is bounded by
$$
 |c_k|\le g_{rk}=(x_{rk}^2+y_{rk}^2)/\eta,\qquad
 \sum_k g_{rk}\le G=R/\eta .
$$
Here the $g$ are fixed throughout rounding. No term-specific bound needs to be evaluated.

Put $\gamma=1/(10^6 L G^2)$ and take a prime $q$ between $q_0=\lceil\gamma^{-1}\lceil\log_2(8d+1)\rceil\rceil$ and $2q_0$. Trial division suffices in $\mathrm{poly}(L)$ time. As in the H1 hash walk, index the $N\le d$ sibling pairs by distinct binary digit polynomials and evaluate these modulo $q$ at each field element to get $q$ hashes with $q$ bins each. The polynomial root bound gives collision fraction at most $\gamma$ for each pair of distinct indices.

Use $J=\lceil100qG\rceil$, $z=1/J$ and $T_0=128 L J^2$ steps, cycling through the $q$ hashes. In each step process every bin in order. Each live $\tau_k$ in that bin moves by the same $+z$ or $-z$. Freeze endpoints. Add to $(P^++P^-)/2$ the survival term
$$
 (1-z^2)^{-\mathrm{step}}\sum_k(1-\tau_k^2)/(100d),
$$
advancing a coordinate's scale to the new step only when its bin is processed. Its average change is nonpositive. The initial combined potential is at most $1.01$.

For one bin the average multiplicative excess of an individual product over the two choices is bounded above by
$$
 2 z^2\sum_{k<l\ \text{in bin}}g_{rk}g_{rl}. \tag{3}
$$
In the product expansion the linear terms cancel. Bound every term of degree at least two by counting a pair of its indices and allowing arbitrary further factors $1+zg_{rk}$. Their product is at most $\exp(zG)\le2$. Dropping the live restriction only increases this bound. Across any one cycle of at most $q$ full steps, each individual product at any prefix is at most $\exp(qzG)\le2$ times its value at cycle entry, for **any** choices. Indeed each coordinate moves at most once per step.

Summing (3) using the cycle-entry values therefore shows that over any prefix of a cycle the sum of all one-bin average increases of the combined potential is bounded above by
$$
 2z^2 q\gamma G^2
$$
times the combined potential at cycle entry. This uses $\sum_{k<l}g_{rk}g_{rl}\le G^2/2$ and the collision bound for the full cycle. Choose the lower estimated child in every bin using the two orientations separately at error $\delta_0=1/(100 T_0 q)$, hence error at most $\delta_0$ on their average. Each choice adds at most $2\delta_0$ beyond the child average.

For every prefix the combined potential is at most
$$
 (1.01+2\delta_0 T_0q)\exp\!\left(2z^2(T_0+q)\gamma G^2\right)<1.5.
$$
This follows by iterating the cycle inequality, including an incomplete last cycle. The oracle promise is inductive. Before each bin a single orientation is at most three and a proposed child increases it by at most the factor $\exp(zG)<4/3$. The bound just proved then propagates to the next prefix. A live coordinate at the end would contribute at least $\exp(128L)/(100dJ)>1.5$. For example, $D=64L^2$, $G=2^{18}L^6$, $q\le 10^8 L^2G^2$ and $\ln J\le 64L$ suffice. This completes the rounding.

## The weighted choice and accounting

It remains to choose between the two admissible global orientations so that the weighted true energy barely increases. For either orientation its completed energy $E_r^\rho$ is at most $R$. The average of the two true energies equals the previous one by cancellation. Put $\alpha=h/(100 LR)$ and compare
$$
 Q^\rho=\frac1M\sum_r W_r
   \prod_k\left(1+\alpha(x_{rk}+\rho\tau_k y_{rk})^2/R\right).
$$
This is the third oracle case. The products lie between $1+\alpha E_r^\rho/R$ and $\exp(\alpha E_r^\rho/R)\le1+\alpha E_r^\rho/R+\alpha^2$. In particular $Q^\rho\le1.5\exp(\alpha)\le4$, and the individual lower bound follows from $W_r$. Choosing the smaller estimate at error $\alpha^2/2$ costs at most
$$
 (R/\alpha)(\alpha^2+1.5\alpha^2)\le 3R\alpha
$$
above the mean of the two true weighted energies $M^{-1}\sum_r W_r E_r^\rho$. Over at most $2L$ levels this costs less than $h$. The root energy is $Z_r^2/C^2$ and the starting energy is $v_r/C^2$. Together with the bound $D$ on the root magnitude this proves (1).

The tolerance may be the minimum of $h^3,\delta_0,\alpha^2/2$. Every coefficient and square argument in the calls has size $\mathrm{poly}(L)$ by the child bounds and the affine representation. For the intercept, the live-coordinate formula is $a_{rj}=(\sigma A_{pj}t_{ij}-t_{ij}^2s_j)/(C(1-t_{ij}^2s_j^2))$. Its constant part has absolute value at most $\lambda u_{ij}^2$, so summing over a block with relative signs or contractions costs at most $\lambda$ before scaling. The supplied-row bound does not require controlling the form at every other vertex of the sign cube. There are only $\mathrm{poly}(L)$ steps, bins and calls. The block coefficients for each call can be generated directly in $O(md)$ arithmetic from the current signs, live grid and the two affine coefficients per coordinate. No table row is inspected outside the charged primitive. Hash construction and survival accounting also take $O(md\,\mathrm{poly}(L))$ work.

The product in (2) matters even when the true energy is constant on average. For four normalized Walsh rows with all coordinates initially $1/2$ in magnitude, merging with all positive relative signs produces energies $(2,0,2,0)$ and then $(4,0,0,0)$. A bound on just the average would miss the concentration. In this example the first interpolated factor for two agreeing children is $1+(1+\rho\tau_k)/(2\eta)$, affine for the entire rounding interval and positive even at cancellation. For an arbitrary smooth cap the exponential of the interpolated cap need not have this property.
