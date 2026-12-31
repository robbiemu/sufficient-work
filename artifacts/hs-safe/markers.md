# A fixed weighted energy can force exact products

Take one integer vector $x$ and a supplied raw sign Hadamard $M$ of dyadic order $D$. Require **only** a sign word $z$ with
$$
 \sum_p K((Mx)_p)\,(M(x\odot z))_p^2
 \ \le\ (1+\eta)\|x\|_2^2\sum_p K((Mx)_p).                         \tag{1}
$$
Here $0\le\eta\le1/2$ may depend on $D$. The weights use the unsigned input, including when the sum of the weights is extremely small. Use the [fixed smooth weight](../hs-lift/smooth.md), writing
$$
 K(v)=k(\alpha v),\qquad
 k(r)=\exp(-1/[r(1-r)]^2)\quad(0<r<1),\qquad k(0)=0
$$
and extending with period one. Put $L=\lceil\ln(128D^2)\rceil$, $B=L^b$, $U=LB$ for any fixed integer $b\ge1$.

**Result.** In each row of the table, at every sufficiently large dyadic $D$ there is **one fixed nonnegative input** with
$$
 \frac{\|x\|_1^2}{\|x\|_2^2}=1+\eta+2U^{-400}+o(U^{-400})
$$
on which deterministic selection costs $\Omega(D\log^2 D/\log\log D)$ adaptive scalar probes including setup. Computation between reads is free.

| Phase | Entry cap |
| --- | --- |
| $\alpha=\sqrt 2$ or $1/D^2$ | $D^{16}$ |
| $\alpha=1/P$, $P$ the least power of two at least $\sqrt D\,U^{1000}$ | $\sqrt D\,U^{1500}$ |

At ratio at most $1+\eta$ the triangle inequality makes (1) automatic. Even on the hard inputs **every sign word** meets the [sharp HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on every sign table by the same inequality. This separates the weighted requirement from peak selection on the very same input. The lower bound still permits near-linear probes.

**A matching algorithm given products.** For $U^{-400}\le\eta\le1/2$ consider the following class, containing the hard inputs in both rows. Outside the two largest entries in absolute value, the vector has absolute mass at most $\eta\|x\|_2/4$. On this class a near-linear deterministic probe bound for (1) is **equivalent**, across dyadic orders, to near-linear deterministic probes for all polynomially bounded integer products.

For the easy direction obtain $Mx$ exactly and thus the weights $w_p=K((Mx)_p)$. Read the two columns $j,l$ of the largest entries. Choose the relative sign so that
$$
                 z_j z_l x_j x_l\sum_p w_p M_{pj} M_{pl}\le 0 .
$$
Set the remaining signs arbitrarily. The two terms alone meet the weighted mean bound without slack by expanding the square. Their magnitude is at most $\sqrt2\|x\|_2$ on every row, so including the other terms increases each square by at most
$$
       (2\sqrt2\,\eta/4+\eta^2/16)\|x\|_2^2\le\eta\|x\|_2^2 .
$$
All signs also meet the sharp peak here. Besides the one product, the cost is at most $2D$ probes and $\widetilde O(D)$ operations in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement), using binary search for the integer part of each polynomially bounded phase. The converse below uses transcript enumeration, so the equivalence is in probes only.

## When four columns suffice without a product

Here is a deterministic test on any table. Read the columns in a set $S$ of size $s$. Compute
$$
 a_p=\operatorname{dist}\left(\alpha\sum_{j\in S} M_{pj}x_j,\mathbb Z\right),\quad
 \rho=\sum_{j\notin S}\operatorname{dist}(\alpha x_j,\mathbb Z),\quad
 T=\sum_{j\notin S}|x_j|.
$$
Every completion has weights between $w_p^-=k(\max(0,a_p-\rho))$ and $w_p^+=k(\min(1/2,a_p+\rho))$ by the triangle inequality on the circle and monotonicity of $k$ up to $1/2$. Stop if
$$
        (\|x_S\|_2+T)^2\sum_p w_p^+
          \le (1+\eta)\|x\|_2^2\sum_p w_p^- .                        \tag{A}
$$
Sign the read part to make its squared energy with weights $w^+$ at most $\|x_S\|_2^2\sum_p w_p^+$. Add one signed column at a time, maintaining the row sums and choosing the sign making their weighted cross term with the column nonpositive. Set the remaining signs arbitrarily. The triangle inequality in weighted Euclidean norm bounds the full energy by the left side of (A). This uses $sD$ probes and $\widetilde O((1+s)D)$ charged work. The same algorithm given exact weights works with $w^+=w^-=w$, extending the product upper bound to any polylogarithmic $s$ with $T\le(\sqrt{1+\eta}-1)\|x\|_2$. Failure of (A) gives no conclusion.

**Example with matching order of growth.** For the smaller rational period take $N=P U^{450}$ and use four entries $N,N,P/8,P/8$ followed by $\lfloor\sqrt D\rfloor$ ones and zeros elsewhere. Read the four columns, numbered 0 through 3. The center distances are $1/4$ when columns 2 and 3 agree, zero otherwise. Each case occurs on half the rows by orthogonality. Since $\rho\le U^{-1000}$ and $T/N\le U^{-1450}$, the ratio of the two weight totals in (A) is $1+O(U^{-1000})$ by differentiability and $k(1/4)>0$. Therefore (A) holds for every $U^{-400}\le\eta\le1/2$ at large $D$. This gives linear probes and near-linear charged work on arbitrary supplied tables, with every sign word again meeting HS.

At least $(1-\eta-o(1))D$ probes are necessary. Use the [grid](../hs-transcripts/score-gap.md) with $n=D/4$, raw Walsh $W_4,W_n$, and independent private signs $\xi_{yi}$, setting
$$
   M[(a,y),(i,j)]=W_4[a,i]\,\xi_{yi}\,W_n[y,j] .
$$
Orthogonality follows by summing over $j$ for distinct $y$, then over $i$ for equal $y$. Place the four designated entries at $(i,0)$. Each cell reveals one private sign. At fixed $y$ and both rows where columns 2 and 3 agree, the product of columns 0 and 1 equals $g_y=\prod_i\xi_{yi}$ since the four Walsh signs multiply to one. Answer the last distinct private sign of each completed group of four so the revealed $g_y$ alternate. The earlier replies in that group can be arbitrary.

After completing $q$ groups, set every undetermined $g_y$ equal to the returned sign product $z_0z_1$. At least a fraction $1-\lceil q/2\rceil/n$ of groups match. On their agreement rows the signed sum has magnitude at least $2N-P/4-T$. Every agreement row has weight $k(1/4)+o(1)$ and the others have weight $o(1)$, uniformly. Thus the weighted mean square divided by $\|x\|^2$ is at least $2(1-\lceil q/2\rceil/n)-o(1)$. Equation (1) forces $4q\ge (1-\eta-o(1))D$. This is a lower bound after allowing all off-support and adaptive probes.

## How much product information is necessary?

Let $E(D)$ be the worst optimal depth for (1) on one allowed input, $J(D)$ the analogous cost for just the loose peak $B\|x\|_2$ on one indicator. Write $P_*(t,m)$ for the worst optimal depth of exact multiplication by a supplied order-$t$ sign Hadamard on one integer vector of maximum magnitude $m$ or less. For polynomially bounded $m\ge1$, the following hold at large dyadic $t$.

For the first row, $P_*(t,m)\le O(1) E(16t)$, with the constant depending on the polynomial bound. For the second row there are two bounds. In the latter take $W=2^{\lceil(\log_2 t)/2\rceil}$, $D=16Wt$.
$$
 \begin{aligned}
 P_*(t,m)&\le O(\log(2m))\, E(16t^3)/t^2,\\
 P_*(t,m)&\le \lceil\log_2(2tm+1)\rceil\,[E(D)+J(D)]/W .
 \end{aligned}                                                      \tag{2}
$$
In the second bound a solver imposing both conditions can pay for both calls. In particular a product lower bound $\Omega(t^{1+\gamma})$ would imply $\widetilde\Omega(D^{1+2\gamma/3})$ for the combined small-cap task along the corresponding widths. The first row of the table transfers the product exponent unchanged.

The argument combines the [diagonal run for external mask choice](../hs-transcripts/choice.md#the-diagonal-run), the [energy marker](../hs-lift/quotient.md#a-boundary-at-higher-precision) and the [phase encoding](../hs-lift/smooth.md). Here the algorithm is free to choose any mask. The construction makes one marker sign product decisive even with slack and smooth weights. A separate Walsh bit removes signed interference in the small-cap case.

## Two markers and four copies

Fix $D=16n$, a family of order-$n$ sign Hadamards $H$, an integer word $u$ and an integer $R\ge1$ such that $\|Hu\|_\infty\le R$ throughout the family. Thus $\|u\|_2\le R$ by orthogonality. We will use families and parameters for which
$$
                       \delta^2 R^3\ln D=o(1),                       \tag{3}
$$
where $\delta$ is the phase increment below.

Use the raw order-16 Walsh transform across 16 blocks after applying a sign Hadamard in each block. The block index is $(a,c,i,j)$ with four bits. The four tables at $a=c=0$ are $H_{ij}$, chosen separately from the family. All other blocks use raw order-$n$ Walsh, with all ones in column zero. In a row indexed by $(\epsilon,\omega,\sigma,\tau,y)$, where the first four coordinates are signs and $y$ is the inner row, the multiplier on a block is $\epsilon^a\omega^c\sigma^i\tau^j$. Scaled orthogonality and the single path to each entry give a raw sign Hadamard. Each probe sees a public sign or one private sign up to a public factor.

Choose an integer $q$ with $\alpha q=\delta\bmod 1$ for small positive $\delta$, and two positive integer markers $N_0,N_1$ with centered phase residues $e_0,e_1$ of magnitude $o(\delta)$. In block notation the only nonzero parts of the input are
$$
 x_{00ij}=(-1)^j q u,\qquad
 x_{010j}=2qR\,\mathbf e_0,\qquad
 x_{10i0}=N_i\,\mathbf e_0 ,
$$
where $\mathbf e_0$ selects the first coordinate. Negative entries can be absorbed into the corresponding columns of the supplied table, preserving both signed and unsigned products and the probe simulation. Write $\kappa=U^{-400}$. We choose the markers so that
$$
 \frac{(N_0+N_1)^2}{N_0^2+N_1^2}=1+\eta+2\kappa+o(\kappa),
 \qquad |q|R=o(\kappa N_0).                                         \tag{4}
$$
The squared input norm is $N_0^2+N_1^2+q^2(4\|u\|^2+8R^2)$. Whenever $\|u\|_1\le R$ the off-marker absolute mass is at most $8|q|R$, giving the claimed norm ratio.

### What must a successful transcript fix?

Run a deterministic selector on the diagonal $H_{ij}=H$, answering reads by querying the single source. Suppose two survivors $H,H'$ have $Hu\ne H'u$. Denote the two returned marker signs by $z_0,z_1$ and put $\sigma_*=z_0z_1$. Change $H_{00}$ to $H'$ and also change $H_{10}$ if $\sigma_*=+1$, or $H_{11}$ if $\sigma_*=-1$. These choices preserve every observed entry. The word must still work.

Modulo one the unsigned phase of a row is
$$
 \delta\left(\left[\sum_{i=0}^1 \sigma^i(H_{i0}-\tau H_{i1})u\right]_y
                 +4R\omega\,1_{\{\tau=+1\}}\right)
       +\epsilon(e_0+\sigma e_1).
$$
For $\tau=+1$ the vector inside the square brackets is $2(H'-H)u$ at $\sigma=\sigma_*$ and zero at the other sign. For $\tau=-1$ its peak is at most $4R$.

Call the rows with $\tau=+1,\sigma=\sigma_*$ the favored rows. Every other row has phase distance to an integer at most $4R\delta+o(\delta)$. At least one favored row has distance at least $(4R+4)\delta-o(\delta)$ by integrality, parity and the choice of $\omega$. All distances are at most $8R\delta+o(\delta)=o(1)$ by (3). On $(0,1/4]$,
$$
                 (\ln k)'(r)=\frac{2(1-2r)}{[r(1-r)]^3}\ge r^{-3}.
$$
Evenness and integration over the gap show that the total weight outside the favored rows divided by their weight is at most
$$
               D\exp\{-\Omega(1/(\delta^2R^3))\}=o(\kappa).
$$

The signed marker sum on a favored row is $\epsilon z_0(N_0+N_1)$. For rational phases our markers have **zero** residues. The two rows differing in $\epsilon$ have equal weights and identical signed contributions from all other positions. Averaging their squares gives at least $(N_0+N_1)^2$, regardless of these other contributions. In the irrational case we use only $\|u\|_1\le R$, so the other contributions are $o(\kappa N_0)$ pointwise by (4). In either case the weighted mean signed square divided by $\|x\|^2$ is at least $1+\eta+2\kappa-o(\kappa)$. This contradicts (1).

Thus on the diagonal every survivor has the **same exact $Hu$**. Enumeration can report it. No decoding algorithm in near-linear charged time follows. The proof uses the transcript of a solver, including the entries it read. Access to the returned mask alone would give no such transcript.

## Parameters and product bounds

Take $r\in(0,1)$ satisfying $2r/(1+r^2)=\eta+2\kappa$. For a base integer $N$ put $N_0=U^{450}N$, $N_1=\operatorname{round}(r U^{450})N$. Both are positive eventually and the ratio error in (4) is $O(U^{-450})$.

**Original phases.** Use $n=t$, $\|u\|_\infty\le\lfloor t^{1/4}\rfloor$ and $R=t\lfloor t^{1/4}\rfloor$. For the rational phase take $q=1$, $\delta=1/D^2$ and $N=D^2$. For $\sqrt2$ take the first denominator $Q\ge D^2$ from $p+Q\sqrt2=(1+\sqrt2)^l$. Use $q=\pm Q$ with the sign giving positive residue $\delta=|\sqrt2 Q-p|$. Take $N$ the first such denominator at least $D^6$. The norm identity $p^2-2Q^2=\pm1$ and the recurrence give $1/(4Q)\le\delta\le1/Q$ and consecutive denominators within a factor three. Hence $\delta\asymp D^{-2}$ and the marker residues are $O(U^{450}/D^6)$. In both cases (3) holds since $R^3=O(D^{15/4})$. The remaining size condition in (4) and the cap $D^{16}$ follow directly. One call fixes $Hu$. Signed base-$(1+\lfloor t^{1/4}\rfloor)$ digits suffice in a constant number of calls for every polynomial input bound.

**Smaller rational period.** Take $q=1$, $\delta=1/P$ and $N=P$. Let $n=Wt$. As in the [packet construction](../hs-transcripts/single-defect.md), use a family
$$
 H[(w,y),(j,v)]=A_w[y,j]\,W_W[w,v],
$$
with $W$ independent arbitrary order-$t$ sign Hadamards $A_w$ and raw Walsh $W_W$ of order $W$. The packet transform followed by the $A_w$ is scaled orthogonal. A cell uses one private entry. Put $u_{jv}=f_j 1_{\{v=0\}}$, so $Hu$ reports **all** $A_w f$.

* With $W=t^2$ take any ternary $f$ and $R=t$. Then $R^3=n$, giving (3) since $P^2\ge D U^{2000}$. The markers are at most $2\sqrt D\,U^{1450}$ and $R=o(\kappa N_0)$. The same reasoning applies to any $W\ge t^2$.
* With $W=2^{\lceil(\log_2 t)/2\rceil}$, prescribe any support $S$ in $[t]$. First obtain signs on its copy in packet positions $v=0$ with the loose peak. This uses one order-$D$ call on an indicator in a single block with inner table $H$. For the resulting $f$, equal to these signs on $S$ and zero elsewhere, every surviving $H$ has $\|Hu\|_\infty\le R=\lceil B\sqrt t\rceil$. Now $R^3=O(B^3D)$, still sufficient for (3), (4) and the cap. Run the energy selector afresh. This is where the extra Walsh bit matters since $\|f\|_1$ may exceed $N_0$.

For either choice answer probes independently in each $A_w$ so its optimal remaining depth falls by at most one per read. Such a branch exists by the decision-tree recurrence. The task per table in the first case is exact multiplication by the given ternary $f$. In the second it is choosing signs on $S$ and giving their product exactly. Even on an adaptive path the survivors form a Cartesian product since every read constrains just one table. All tables are fixed on the respective products at the leaf. The common signs supply a valid choice for each table separately. Thus the total cost is at least $W$ times the corresponding single-table depth.

In the first case signed binary digits give the first bound of (2). In the second, for an integer vector $v_0$ use the odd coordinates of $v_i$ for $S$, obtain $f_i$ and $A f_i$, and put $v_{i+1}=(v_i-f_i)/2$. After $\ell=\lceil\log_2(2tm+1)\rceil$ steps, $\sum_{i<\ell}2^i A f_i$ determines $A v_0$ modulo $2^\ell$ and hence exactly by its range. This gives the other bound.

**The converse for two large entries.** The original-phase reduction and the first bound in (2) use only $\|u\|_1\le R$. Thus all calls there have absolute mass outside the two largest entries at most $8|q|R=o(\kappa N_0)$ by (4). They belong to the stated class for $\eta\ge\kappa$. Near-linear probe bounds for this class therefore suffice for near-linear product probes in both rows of the table.

**One fixed hard input.** For the original phases take $t=D/16$. For the smaller period take $n=D/16$, the largest dyadic $t\le n^{1/3}$ and $W=n/t$. In both cases use the indicator of a prescribed half of $[t]$ for the source product, with no preliminary signs. Its exact product is at least as hard as returning any signs and their product. By the [spine bound](../hs-transcripts/spine.md) this costs $\Omega(t\log^2t/\log\log t)$ per independent table. Since $\log t=\Theta(\log D)$ and the total inner order is $D/16$, this proves the lower bound. All those inputs have $\|u\|_1\le R$.

## A discontinuous weight needs less room

For the [single bit](../hs-lift/smooth.md#one-bit-or-a-piecewise-quadratic-weight), take either rational period $P$ above, including $P=D^2$ in the original variant. Select rows at phase distance greater than $1/4$, allowing either value at ties. Replace the offset $2R$ in each of the two public positions by $P/8-1$ and keep $q=1$, $N=P$. It suffices to have $R=o(P)$. Indeed nonfavored rows have absolute phase numerators at most $\max(4R,P/4-2)$, strictly below the threshold. At least one favored row exceeds it by two or more and all numerators have magnitude below $P/2$. There are no ties because at $\tau=+1$ the displacement from the signed offset is a multiple of four. Hence the averaging over $\epsilon$ still applies.

The marker norm calculation still holds since the offset is $O(P)=o(\kappa N_0)$. Thus for $P=D^2$ the original product bound applies. Even for the small period one can take **$W=1$** in the loose-signing argument, since $R=\lceil B\sqrt t\rceil=o(P)$ at $D=16t$. This gives $P_*(t,m)\le\lceil\log_2(2tm+1)\rceil [E(16t)+J(16t)]$ for that bit task. This observation concerns extraction, without claiming a small-cap bit encoder for the signing walk.

## Example and limit

Take $t=n=2$, $D=32$, $H=W_2$, $H'$ obtained by negating column zero, $u=(1,0)$ and $R=2$. Use the smooth rational phase $1/1024$ with $N_0=4096,N_1=2048,\eta=1/2$. The changed product gives $2(H'-H)u=(-4,-4)$. On favored rows the two absolute phase numerators are $4,12$. The other rows have magnitude at most 8. Each pair differing in $\epsilon$ has equal weight. Run `python3 -B artifacts/hs-safe/markers.py` for the [finite check](markers.py). It covers all 48 ordered pairs of order-two tables with different first columns, their diagonal and both switches, and all signs on the eight nonzero positions. The 36,864 comparisons use rational bounds on log weights. It also checks 36 packet products.

The check also tests (A) at $D=32$ with a toy period $2^{18}$, markers $64$ times that period, five unread unit entries and $\eta=1/2$. Rational bounds on the weight intervals certify all 256 possible group parity patterns with the first three column multipliers set to one. These finite scales illustrate the identities outside the asymptotic parameter prescription.

The gap calculation needs (3). For example using the smaller period with $t=n$ and $R$ of order $\sqrt t$ does not give it. Also, an error allowance against the unweighted energy on **all** rows would swamp the small weights here. Finally the constructed requests need not arise in the [signing walk](../hs-lift/smooth.md#two-uses-in-the-walk). The obstruction is to solving the stated weighted problem uniformly, leaving room for implementations specialized to actual proposals.
