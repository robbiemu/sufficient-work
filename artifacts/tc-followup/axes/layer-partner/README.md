# Several close levels against one arbitrary spectrum

Internal Codex AI calculation for [weighted support](../../plans/weighted-planes.md). Independent review pending.

On orthogonal reducing planes take positive priced spectra $a,b$, interior ordinary angles $\alpha_i$, no additional active directions and arbitrary private widths. Use orthonormal frames in
$$
 M=U\operatorname{diag}(a)R^\top,\quad
 N=V\operatorname{diag}(b)S^\top,\quad U^\top V=\operatorname{diag}(\cos\alpha_i).
$$
Write $w_i=\cos\alpha_i+\sin\alpha_i-1$ and $e(N)=\|N\|_{1,e}-\|N\|_*$, the sum of absolute entries less nuclear norm.

**Claim.** The spectrum $a$ is arbitrary. Suppose $b_+/b_-\le501/500$ for the largest and smallest scales of $b$. List the distinct **squared** scales as $\lambda_0<\dots<\lambda_k$ and set
$$
 \mathcal L=\max_{0\le j\le k}
 \sum_{r=0}^{k-1}
 \frac{\lambda_{r+1}-\lambda_r}{|\lambda_r+\lambda_{r+1}-2\lambda_j|}.
$$
If $\mathcal L\le17/5$, then
$$
               e(M)+e(N)\ge\sum_i\min(a_i,b_i)w_i .                 \tag{1}
$$
Each summand is at most one. This includes **up to four arbitrary levels** within the ratio, with any multiplicities, and some longer lists. The test is invariant under scaling either spectrum. It proves the exact conditionally randomized polygon and its deterministic contacts under the assumptions below.

## Reducing the problem to one matrix

For a projector $P$ with orthonormal frame $V_P$ define
$$
 D(P)=\sum_j\sqrt{P_{jj}}-\operatorname{rank}P,\qquad
 C(P)=\max_J\left(\|JV_P\|_*+\|(I-J)V_P\|_*-\operatorname{rank}P\right)
$$
where $J$ ranges over coordinate projections. Row lengths bound both nuclear norms, so $C\le D$. Write $P_s$ for the left spectral projection of $N$ on singular scales above $s$. By [the pivot estimate (2)](../layer-pivots/README.md#two-estimates), checked [for any number of levels](../../reviews/layer-prices/review.md#checking-the-pivot-inequality), it suffices to prove
$$
 e(N)\ge b_-D(P_0)+\int_{b_-}^{b_+} C(P_s)\,ds .                    \tag{2}
$$
We prove (2) with strictness if any row has two nonzero entries. The [two-level proof](../layer-pivots/partner.md) replaces the polar matrix by disjoint columns. We retain that step and use a variance estimate for the cost of multiple cuts.

## A cut estimate in private coordinates

Let $Q=UU^\top$ be any projection with an orthonormal frame, $q_i=Q_{ii}$, $X=\operatorname{diag}(\sqrt{x_i})$, $Y=\operatorname{diag}(\sqrt{1-x_i})$ for $x_i\in[0,1]$. Then
$$
 \|XQ\|_*+\|YQ\|_*-\operatorname{tr}((X+Y)Q)
 \ \le\ \tfrac12\sum_i\sqrt{q_i(1-q_i)}.                            \tag{3}
$$
Choose the frame so $U^\top X^2 U=\operatorname{diag}(z_l)$, put $p_{il}=U_{il}^2$, and let $f(z)=\sqrt z+\sqrt{1-z}$. The left side is
$$
 \sum_{i,l}p_{il}\big[f(z_l)+f'(z_l)(x_i-z_l)-f(x_i)\big].
$$
Indeed $z_l=\sum_i p_{il}x_i$ and $U^\top Y^2 U=I-U^\top X^2U$. For $z_l=0,1$ the contribution is zero since $x_i=z_l$ on that column's support. For $0<z<1$ the tangent gap obeys
$$
 f(z)+f'(z)(x-z)-f(x)
 =\frac{(\sqrt x-\sqrt z)^2}{2\sqrt z}
   +\frac{(\sqrt{1-x}-\sqrt{1-z})^2}{2\sqrt{1-z}}
 \le \frac{|x-z|}{2\sqrt{z(1-z)}} .
$$
For $x\ne z$ the ratio to the upper bound is
$$
 \sqrt{1-z}\frac{|\sqrt x-\sqrt z|}{\sqrt x+\sqrt z}
 +\sqrt z\frac{|\sqrt{1-x}-\sqrt{1-z}|}{\sqrt{1-x}+\sqrt{1-z}} .
$$
Both terms increase toward the endpoint on either side of $z$. At zero the ratio is $s+c(1-s)/(1+s)\le1$ for $c=\sqrt z$, $s=\sqrt{1-z}$, and at one interchange $s,c$.

The nonzero columns of $XU$ are orthogonal, and likewise for $YU$. Normalize them and use the row length bound of one. With $0/0=0$ on supported endpoint pairs this gives
$$
 \sum_l p_{il}\frac{(x_i-z_l)^2}{z_l(1-z_l)}
 =\sum_l p_{il}\left(\frac{x_i^2}{z_l}+\frac{(1-x_i)^2}{1-z_l}-1\right)
 \le x_i+(1-x_i)-q_i .
$$
Omit all pairs with zero $p_{il}$. Cauchy–Schwarz over $l$ proves (3).

## Variation across spectral levels

For a random variable $Z$ supported on $\{\lambda_j\}$ and $p(t)=\Pr(Z>t)$ we have
$$
 \int_{\lambda_0}^{\lambda_k}\sqrt{p(t)(1-p(t))}\,dt
 \le \sqrt{\mathcal L\,\operatorname{Var}(Z)} .                     \tag{4}
$$
Let $m$ be the mean. Write the variance as the sum over intervals $[u,v]=[\lambda_r,\lambda_{r+1}]$ of contributions from integrating $2(t-m)p(t)$ above $m$ and $2(m-t)(1-p(t))$ below $m$. This follows by integrating squared distances to $m$ on both sides. Put $p=\Pr(Z>u)$.

* Above $m$, the contribution is $(v-u)(v+u-2m)p$. Below $m$, it is $(v-u)(2m-v-u)(1-p)$. In each case $(v-u)^2p(1-p)$ is bounded by this contribution times $(v-u)/|v+u-2m|$.
* If $u<m<v$, the contribution is $p(v-m)^2+(1-p)(m-u)^2\ge (v-u)^2p(1-p)$. Use multiplier one.

Apply Cauchy–Schwarz across the intervals. The sum of multipliers at a spectral point $m$ is bounded by $\mathcal L$. In a gap it extends continuously with the central multiplier one to both endpoints. The other multipliers are convex there, so the same bound holds throughout. This proves (4).

## Charging the variance to the actual rows

Normalize $b_-=1$ and set $L=501/500$. Let $H=N^\top N$, $A=\max(H,I)$ by spectral calculus, $Q_s=1_{(s^2,\infty)}(H)$ and $q_i(s)=(Q_s)_{ii}$. Thus the private kernel receives the lowest value of $A$. Let
$$
 E=\|N\|_{1,e}-\sum_j\|N_{j,:}\|_2,\qquad
 \sigma_i=\|(I-e_i e_i^\top)A e_i\|,\qquad \Sigma=\sum_i\sigma_i.
$$
Here $\sigma_i$ is the standard deviation of $A$ in the probability distribution of squared overlaps of $e_i$ with its eigenbasis. For $s>1$ the survival probability at $s^2$ is $q_i(s)$. By (4) and $2s\ge2$,
$$
 \tfrac12\int_1^{b_+}\sum_i\sqrt{q_i(s)(1-q_i(s))}\,ds
 \le \tfrac14\sqrt{\mathcal L}\,\Sigma .                             \tag{5}
$$

We claim $\Sigma\le2.03 E$. A scalar contraction of eigenvalues decreases variance, by taking half the expected squared difference of two independent copies. Also $\sigma_i\le h=(L^2-1)/2$ by testing the midpoint. Hence
$$
 \sigma_i\le\min\left(h,\|(I-e_i e_i^\top)H e_i\|\right).
$$
The triangle inequality and subadditivity of $t\mapsto\min(h,t)$ reduce the claim to each row $x$ of absolute sum $l$ and length $m\le L$, with $t$ denoting the absolute sum outside a largest entry of magnitude $u$. We need
$$
          \sum_i\min(h,|x_i|\sqrt{m^2-x_i^2})\le 2.03(l-m).         \tag{6}
$$
Appending entries in decreasing absolute order increases the length by at most $\sqrt2-1$ times each appended magnitude. Thus $l-m\ge(2-\sqrt2)t$.

* For $m\le4/5$ the uncapped sum is at most $(1+\sqrt2)m(l-m)$. For $m>0$ divide by $m$ to prove this at unit length. When $l\le\sqrt2$, use $l^2-1$ by bounding each tail length by its absolute sum. For $l\ge\sqrt2$, Cauchy–Schwarz gives $\sqrt{l(l-\sum_i|x_i|^3)}\le\sqrt{l^2-1}$, which suffices.
* For $t\ge1/80$ bound the largest position by $h$ and the others by $Lt$ in total. Then $h+Lt\le(80h+L)t\le2.03(2-\sqrt2)t$.
* Otherwise $m>4/5$ and $t<1/80$. Then $m+u>3/2$, since $u\ge m-t$. Hence $l-m\ge t-t^2/(m+u)\ge119t/120$. The sum is at most $2Lt$, proving (6).

## Transferring the cut to disjoint columns

Write $B=A^{-1/2}$ and $Y=NB$, the polar partial isometry, so $P_s=YQ_sY^\top$. In this section $Q=Q_s$, $q_i=q_i(s)$ and $1<s<b_+$. Set
$$
 x_j=\|Y_{j,:}\|,\quad
 T_s=\sum_{j:x_j>0}\frac{\|(YQ)_{j,:}\|^2}{x_j}.
$$
Testing each row of $N$ against its normalized polar row and using $N=Y+\int_1^{b_+}YQ_s\,ds$ gives
$$
 e(N)\ge D(P_0)+E+\int_1^{b_+}(T_s-\operatorname{rank}Q_s)\,ds .       \tag{7}
$$

Keep one largest entry per row in $N_0$. By the row bound above $\|N-N_0\|_{1,e}\le1.71 E$, and disjointness gives $\|N_0\|_{\rm op}\le L$. Put $D=\operatorname{diag}(\|B e_i\|)$, $Z=N_0 D$ and $\Delta=\|Y-Z\|_*$. The row lengths of $Z$ equal those of $N_0 B$, so
$$
 \sum_j|x_j-\|Z_{j,:}\||\le1.71E,\qquad
 \Delta\le1.71E+0.51\Sigma\le2.75E .                                \tag{8}
$$
Indeed the discarded part times $B$ costs at most $1.71E$ in summed row lengths and nuclear norm. For $d_i=D_{ii}$,
$$
 \|(B-D)e_i\|^2=\frac{2d_i}{d_i+B_{ii}}(d_i^2-B_{ii}^2)
 \le\frac{2L}{L+1}\frac{\sigma_i^2}{4}.
$$
Use $B_{ii}\ge1/L$, $d_i\le1$ and the Lipschitz constant $1/2$ of $z^{-1/2}$ on $[1,\infty)$ in the variance comparison. Sum column lengths and multiply by $L$ to obtain (8).

For a coordinate cut $J_1=J,J_2=I-J$ define $s_{li}=\|J_l Z e_i\|$, $\ell_i=\|Z e_i\|$, and write $(s_{1i},s_{2i})=\ell_i(c_i,d'_i)$ for a unit vector in the closed positive quadrant, chosen arbitrarily if $\ell_i=0$. Then
$$
 T_s\ge\sum_i q_i(s_{1i}+s_{2i})-2\sqrt2\Delta-1.71E .               \tag{9}
$$
In a nonzero row of $Z$ on side $l$ with sole entry $z$ in column $i$, multiply
$$
 \|(YQ)_{j,:}\|^2/x_j\ge2\operatorname{sgn}(z)(YQ)_{ji}-q_i x_j
$$
by $|z|/s_{li}\le1$. This follows by completing a square against $Qe_i$. The first terms sum to twice the pairing with $YQ$ of the two matrices of normalized columns of $J_l Z$, using zeros for missing columns. Their sum has operator norm at most $\sqrt2$ by disjoint supports. Replacing $Y$ by $Z$ therefore costs at most $2\sqrt2\Delta$, and replacing $x_j$ by $|z|$ costs at most $1.71E$ by (8). The resulting sum gives (9).

Shorten the columns of $Z$ longer than one, giving $Z'$. The removed lengths sum to at most $\Delta$ by testing $Z-Y$ against the disjoint normalized columns on those positions. Thus $\|Y-Z'\|_*\le2\Delta$. For the projector $K$ selecting $\ell_i<1$ we have
$$
 \sum_i q_i(1-\ell_i)_+
 \le\operatorname{tr}KQ(Y^\top Y-Z^\top Z)
 \le (1+L)\Delta .                                                   \tag{10}
$$
Indeed $QY^\top Y=Q$, $Z^\top Z=\operatorname{diag}(\ell_i^2)$ and $KQ$ is a contraction.

Replacing $Y$ by $Z'$ in the sum of the two cut nuclear norms costs at most $2\sqrt2\Delta$ by stacking dual contractions on opposite sides. Disjoint supports and $\|Z'e_i\|\le1$ then let us bound the two norms by those in (3) with diagonal entries $c_i,d'_i$. Using (10) and (9) gives
$$
 \begin{aligned}
 \sum_l\|J_l YQ\|_*
 &\le 2\sqrt2\Delta+\sum_i q_i(c_i+d'_i)+\tfrac12\sum_i\sqrt{q_i(1-q_i)}\\
 &\le T_s+\sqrt2(5+L)\Delta+1.71E+\tfrac12\sum_i\sqrt{q_i(1-q_i)}\\
 &\le T_s+26E+\tfrac12\sum_i\sqrt{q_i(1-q_i)} .
 \end{aligned}
$$
Maximizing the left side gives $C(P_s)+\operatorname{rank}Q_s$. By (5) the integrated shortfall of $T_s$ is at most
$$
        \left(\frac{26}{500}+\frac{2.03}{4}\sqrt{17/5}\right)E < E
$$
when $E>0$, and is at most zero otherwise. Equation (7) proves (2), also for a flat list by the empty integral. Rescale by $b_-$. Equality forces $E=0$, as claimed.

## Prices and scope

Apply (2) to the [pivot estimate](../layer-pivots/README.md#two-estimates) using $C(P_s)\le D(P_s)$ at the lowest interval. This proves (1). The [contact argument](../layer-pivots/README.md#equality-at-a-positive-price) and [its audit](../../reviews/layer-prices/review.md#contacts-and-limits) use the partner hypothesis only for this inequality and its equality implication. In brief, $E=0$ gives disjoint columns on the partner side. Equality on the full lowest cut forces at most one entry on each side per column. All pivots of $M$ are isolated by strictness in the pivot proof. Each meets a unique two-entry partner column. Strict concavity on the lowest cut forces constant ordinary cosine on the corresponding singular support. Each such column is a singular vector, so its scale $b$ is constant there. Its actual charge $bw_i$ must equal the integrated pivot charge $\min(b,a)w_i$. Full use of the price credit forces assignment of each strict $a_i>b_i$ to the partner task. This argument permits arbitrary multiplicities at every level.

In the [free-axis model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) take products $C_t=AB_t$ of operator norm at most one. Use a common orthogonal output change, private orthogonal inputs, an invertible common inner change and one reused weight draw. Adjacent ternary rounding in range has correct scalar and product means conditional on any supplied mode. Subtract the floors $\|C_t\|_*-\|C_t\|_F^2$ from expected squared Frobenius losses to obtain excesses $E_t$. Since $z^2\ge|z|$ on integer outputs, each excess dominates the corresponding oriented entrywise excess.

For unpriced scales $A_i,B_i$ use $a=A,b=\rho B$ at each $\rho>0$. In $(E_2,E_1)$ coordinates start at $(0,\sum A_i w_i)$ and add $(B_iw_i,-A_iw_i)$ in decreasing $A_i/B_i$ order. Interpolate between successive points and continue at zero first excess. Negative second budgets are infeasible. Equation (1) gives all the supporting prices. Align one task per plane and use distinct private singular columns, with the [shared partial identity](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) lifting through the shared image. Charge $2k(m+n_1+n_2)$ scalar bits for weight size $m\times k$ and private widths $n_t$, plus one supplied bit for mixing neighbors at an unconditional budget. On the declining boundary deterministic contacts are exactly whole-plane assignments at a supporting price, including subsets at ties. Compactness of the outer axes extends this conclusion to limiting cost pairs.

## Example and boundary

For nine planes take $A_i=(10-i)/10$, $B_i=(3999+i)/8000$ for $1\le i\le9$. Alternate cosine-sine pairs $(3,4)/5,(7,24)/25$. The ratio is $501/500$ and $3.35<\mathcal L<3.36$. At price one the first four planes pay on task two and the rest on task one, giving $(E_2,E_1)=(32011/50000,63/125)$. A single minimum-scale charge on the partner misses all three increments $B_i-B_1$ on planes 2 through 4 when those planes align on the first task.

For equally spaced squared levels, a spectral point with $l$ gaps on one side and $r$ on the other contributes $\sum_{i=1}^{l}1/(2i-1)+\sum_{i=1}^{r}1/(2i-1)$ to the maximum. Ten levels already give $\mathcal L>17/5$. Making the spacing smaller preserves this obstruction to the test. A scalar variation estimate cannot have a universal constant in (4). For a symmetric distribution on $0,\pm1,\dots,\pm n$, put $\Pr(Z\ge j)=\Pr(Z\le-j)=1/(4(2j-1)^2)$ for $1\le j\le n$. The variance is half the odd harmonic sum, while the left side of (4) is at least $\sqrt3/2$ times that sum. Translation and positive scaling put every such example in the required window. The matrix question remains whether the normalized singular vectors in (3) can control several such row distributions together.

This leaves general (1), deterministic interiors and the [full OP4 question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open.

## Replay

The [checker](check.py) uses rational arithmetic and square-root bounds for the constants, cut examples, spectral test and price example. The proofs supply the general estimates. Run from the repository root with assertions enabled.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/layer-partner
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
