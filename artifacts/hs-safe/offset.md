# One paid row replaces the collision partitions

Consider the [fixed smooth task](../hs-lift/smooth.md) on a supplied order-$d$ raw sign Hadamard $A$. Use the same $n\le d$ integer inputs, $L=\lceil\ln(128d^2)\rceil$, $B=L^b$ for fixed integer $b\ge1$, $U=LB$, and put $g=\lceil\log_2 L\rceil$. The word must have raw peaks at most $B\|x_i\|_2$ and satisfy

$$
 \sum_{ip} K((Ax_i)_p)\left[(A(x_i\odot z))_p^2-(1+\eta)\|x_i\|_2^2\right]\le0.
$$

A deterministic $\widetilde O(nd)$ solver in the project's charged model suffices for sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in either of the following regimes, separately. Use the period-one smooth bump of the cited task with phase $\alpha$ times the unsigned integer.

| Phase $\alpha$ | Entry cap | Sufficient relative slack $\eta$ |
|---|---|---|
| $\sqrt2$ or $1/d^2$ at dyadic orders | $d^{16}$ | $1/(g^2L^4B^2)$ |
| $1/P$, least dyadic $P\ge\sqrt d\,U^{1000}$ | $\sqrt{nd}\,U^{1500}$ | $1/(g^3L^5B^2)$ |

These sufficient conditions stay at the same table and order. At $b=1$ the first denominator is $L^6g^2$. Neither condition gives the missing algorithm. Even a small relative slack can be demanding if the total weight is tiny.

## The move and its cost

Use the [relative walk](../hs-lift/quotient.md#scores-of-the-relative-walk), including its public survival score. Let $m\le d$ and normalize the bank to $u_i$ or zero. Put $\lambda=\sqrt{2\ln(4md)}$, $C=\lceil e^4\lambda\rceil$ and $t_{ij}=\tanh(\lambda u_{ij})$ when $|\lambda u_{ij}|<2$, zero otherwise. For interior state $s$ set $\delta_j=1-s_j^2$,

$$
 W_{ip\sigma}=\prod_j(1+\sigma A_{pj}t_{ij}s_j),\quad
 F=(2md)^{-1}\sum_{ip\sigma}W_{ip\sigma},\quad
 J_n=(1-h^2/8)^{-n}(10d)^{-1}\sum_j\sqrt{\delta_j}.
$$

Here the subscript on $J$ counts steps. Use $F+J_n$ as score. The scaled relative derivative for label $i$, row $p$ and orientation $\sigma=\pm1$ is

$$
 a_j=u'_j+\sigma A_{pj}v_j,\quad
 v_j=\frac{t_{ij}\delta_j}{C(1-t_{ij}^2s_j^2)},\quad
 u'_j=-t_{ij}s_jv_j .
$$

We suppress $i$ in these vectors. As in that walk $|v_j|+|u'_j|\le |u_{ij}|$, $\|u'\|_1\le\lambda$.

For the large cap use just one class of all columns. For the smaller cap partition by dyadic magnitude of $\max_i|u_{ij}|$ down to $1/\sqrt d$, including one final class below that cutoff. Write $r$ for the number of nonempty classes. In the latter case for a class $G$ of size $k$, $\max_{i,j\in G}|u_{ij}|\le2\sqrt{m/k}$ since the squared envelope sums to at most $m$. We have $r=1$ or $r=O(L)$ respectively. For each $G$ obtain a single word $z$ as described below. Use both orientations of $w=\sqrt r\,1_G z$ in the proposal

$$
 s'_j=s_j\pm h\delta_j w_j,\qquad
 h^2=\frac1{g L^3rB^2},\qquad T=128L/h^2 .
$$

In the large-cap case there are just two proposals. Every coordinate has mean square one over the proposed directions. We will prove, with the row, label and orientation distributed proportionally to $W$ and the directions uniformly,

$$
 |a^\top w|=O(\sqrt r B),\qquad
 \mathbb E[(a^\top w)^2-\textstyle\sum_j a_j^2 w_j^2]
      \le O(rL\eta+rB^2U^{-10}+U^{-80}).                              \tag{1}
$$

## Recover the affine quadratic by restricting at most two signs

Fix a class $G$ and restrict $v,u'$ to it. Call $j\in G$ heavy for this label when $|t_{ij}|\ge U^{-10}$. There are at most $\lambda^2 U^{20}$ such sites. Split $u'=b+c$ into heavy and light parts.

Pay for **one full row**, say row zero, once for the entire walk. Include peak-only tests on $v$ and on $(A_{0j}c_j)_j$ in the same direction call. The signed projection on the paid row of the second test is exactly $c^\top z$. Thus simultaneously for every $p$,

$$
 |(A(v\odot z))_p|\le B+U^{-300},\qquad
 |c^\top z|\le B U^{-10}+U^{-300}.
$$

In fact $\|c\|\le U^{-10}$. The first bound and $\|u'\|_1\le\lambda$ give the peak in (1). Dropping $c$ changes the unscaled square by at most $O(B^2 U^{-10})$ pointwise. Dropping $c$ in the subtracted diagonal changes it by $O(U^{-10})$.

For heavy $j$ put $p_j=t_{ij}^2/(2\lambda^2)>0$ and $p_*=1-\sum_jp_j\ge1/2$. To restore the heavy part, write

$$
 D_p(f)=(A(f\odot z))_p^2-\|f\|^2,\qquad
 e'_j=\sigma A_{pj} b_j e_j
$$

with $e_j$ the coordinate vectors. At row $p$ and orientation $\sigma$ use the following list of vectors.

* $\sqrt{p_*}\,v$.
* For each heavy $j$, $\sqrt{p_j}\,v+e'_j/\sqrt{p_j}$.
* For each heavy pair $j<k$, $\sqrt{p_k/p_j}\,e'_j+\sqrt{p_j/p_k}\,e'_k$.

Then exactly

$$
 \sum_{f\text{ on list}}D_p(f)
    =D_p(v+\textstyle\sum_j e'_j)
    =\big[(b+\sigma A_{p,:}\odot v)^\top z\big]^2-\|b+\sigma A_{p,:}\odot v\|^2 . \tag{2}
$$

Indeed $D_p$ has zero diagonal as a quadratic in $f$. The first two lines recover $D_p(v)$ and all its mixed terms with the offsets. The last supplies precisely the missing offset pairs. With two heavy sites, their missing cross term is $2b_j b_k z_jz_k$. The pair contributes this for any positive $p_j,p_k$, even when the two signs of the row differ. Dropping these pairs would leave a gap already on two sites.

For every row and orientation the sum of the squared norms on the list is $O(L)$, since $|b_j|/\sqrt{p_j}\le\sqrt2\lambda |v_j|$ and $\sum p_j\le1$. Each $|f_j|$ is bounded by $(1+2\sqrt2\lambda)|u_{ij}|$. These bounds permit a common rescaling by $1/H$ with $H=10(1+\lambda)$, giving norms at most one and, in the class version, maximum entries at most $2\sqrt{m/k}$.

**How to specify these vectors without seeing the row.** Write $\sigma=\xi A_{p0}$ and include $\xi=\pm1$. Put $y_{ij}=\operatorname{atanh}(t_{ij}s_j)$, $c_i=\prod_j\sqrt{1-t_{ij}^2s_j^2}$, so $W_{ip\sigma}=c_i e^{\xi A_{p0}(Ay_i)_p}$. For each vector on the list enumerate the at most two relative signs $A_{p0}A_{pj}=\rho_j$ it uses. Use that copy only where all of its guesses hold. No choice of signs is made separately by row.

This restriction works in the [smooth exponential encoding](../hs-lift/smooth.md#making-an-exponential-weight). For $l=0,1,2$ guesses put

$$
 c_*=(e_0+\textstyle\sum_{j}\rho_j e_j)/(1+l).
$$

On used rows $(Ac_*)_p=A_{p0}$. On unused rows the absolute value is at most $1/3$, since the initial plus sign is fixed. This also handles a guess at position zero. Use phase target

$$
 H_*=(a_0+\beta\ln c_i)c_*+\beta\xi y_i,\quad
 a_0=U^{-150},\qquad\beta=1/(\log k)'(a_0)
$$

where $k$ here denotes the period-one bump. At score at most two, $|\ln c_i|,|(Ay_i)_p|=O(\ln d)$. On unused rows the phase has distance at most $a_0/2$ from zero for large $d$. The weight divided by $k(a_0)$ there is at most $d^{-100}$. On used rows the relative error is $O(U^{-280})$ by the cited Taylor bound. Peak-only tests take $H_*=0$.

Apply the fixed-weight oracle once to all the scaled vectors, all labels and the peak tests for this class. The same word must cover them all. With the declared scales the normalized signed projection and norm errors are $O(U^{-340})$ or smaller by [the original encoding](../hs-lift/smooth.md#encoding-two-vectors) or the capped construction below. Divide the energy inequality by its common squared scale and $k(a_0)$, and restore the factor $H^2$ from the list. All estimates can be summed over at most $O(m U^{44})$ primary terms, at most $O(U^{44})$ per label. Used-row errors per scaled vector are $O(U^{-280}(1+B)^2+U^{-340}(1+B))$ times the desired weight. Unused-row errors are $O(d^{-100}(1+B)^2)$. Since $F\ge1/(4md)$ and $m\le d$, even after rescaling, the total relative to $\sum W$ is $O(U^{-100})$. The slack multiplies the actual weighted squared norms, hence costs $O(L\eta)$ after (2). Averaging over classes and accounting for $\sqrt r$ gives (1).

**Comparisons.** Use exactly the [two-coordinate comparison](../hs-lift/smooth.md#two-uses-in-the-walk), with weights $W/2$ on both orientations of the exponential and opposite comparison signs. Each restricted marker $(e_0\pm e_1)/\sqrt2$ has norm one. The public $J$ is included as a constant term, ignoring $mJ<d^{-3}$. The product of the returned signs at zero and one selects a score within $O(\eta+U^{-100}+d^{-3})$ of the lower one when both are at most two. Use a balanced elimination bracket on $2r$ proposals. On the path from a true minimum, loss adds once per level.

## Smaller entries

This implements the capped encoding proposed by ChatGPT 6.3 Pro in §5 of HS-lift-assessment.md. For one call let $k$ be the common class size or two for comparisons. Each primary vector $f$ after any rescaling has norm at most one, support size at most $k$, maximum entry at most $2\sqrt{m/k}$. Each target phase $H_*$ has norm at most one for large orders, since $\|c_*\|\le1$ and $\|y_i\|\le\lambda$.

Round $PH_*$ to $\lceil2\log_2 d\rceil$ fractional binary places. Eliminate the fractional places in order from least significant, at place $j$ using a preliminary loose word on the indicator of the odd numerators to change them by $\pm 1$. Each step changes the transformed vector by at most $2^{-j}B\sqrt d$ in peak. The result $P\widehat H$ is integral with $\|A(\widehat H-H_*)\|_\infty\le (1+B\sqrt d)/P\le U^{-900}$ and $\|\widehat H\|\le2$ eventually. Preliminary calls need only one binary input each.

Let $R=\sqrt k\,U^{400}$, $p=\operatorname{round}(Rf)$, $x=P(p+\widehat H)$. The unsigned phase is correct within that error. To control the signed projection after dividing by $PR$, include in the same final call $P$ times each signed binary digit plane of $P\widehat H$ and of $Rf-p$ truncated toward zero at $\lceil3\log_2 d\rceil$ fractional places. Each plane uses the coordinate sign times the corresponding bit of the absolute value. Restore its place value only in the error calculation. These auxiliaries have phase zero, hence exactly zero weight. Each plane of $\widehat H$ with place value restored has norm at most two by coordinate domination. For the residual the sum of the restored plane norms is at most $\sqrt k$ and the discarded tail has absolute sum at most $d^{-2}$. Consequently the peak error is at most
$$
 \frac{O(B\log d)+B\sqrt k+d^{-2}}R\le U^{-340}.
$$
The norm error is at most $(2+\sqrt k)/R$. Since $|x_j|\le P(2\sqrt m\,U^{400}+3)$ the stated cap holds with $n\ge m$ in the final calls, padding with zeros if necessary. The preliminary answers need not agree.

## Paying for all steps

Use Pro's even-multiplier estimate. Write $Z=\sum_j C a_j w_j$, $R_2=\sum_j(Ca_jw_j)^2$, $M^2=Z^2+R_2$. We have $M^2\le D^2=O(Lr B^2)$, and $\mathbb E R_2=O(L)$. By (1), $\mathbb E M^2=O(L)$. On $|x|=1/(4M)$ for nonzero $M$, the logarithmic series for $\prod_j(1+x C a_j w_j)$ has absolute value at most $1/4+\sum_{l\ge2}4^{-l}/l<1$, by the bound $R_2^{l/2}$ on the sum of absolute $l$th powers. Cauchy's coefficient estimate bounds the degree-$l$ coefficient by $e(4M)^l$. Since $hD=o(1)$ the even average at $\pm h$ is
$$
 1+\tfrac12 h^2(Z^2-R_2)+O(h^4D^2 M^2).
$$
This includes $M=0$ by direct evaluation. Each multiplier separately is $1+o(1)$. The product is precisely the ratio of the new to the old $W$.

Summing upper bounds on the mean multiplicative excess over $T$ steps gives
$$
 O\big(L^2(rL\eta+rB^2U^{-10}+U^{-80})+h^2L^3rB^2\big)=o(1).
$$
The total additive comparison cost is $O(T\log(2r)(\eta+U^{-100}+d^{-3}))=O(1/g)$ in both regimes. The public term $J$ has nonincreasing average, by the [second derivative estimate](../hs-lift/quotient.md#spending-the-directions) using $h\sqrt r=o(1)$ and average coordinate square one. The same relative step bounds its individual growth by $1+o(1)$.

Starting at zero with score $1.1$, the mean bounds and selection loss keep it under $1.2$ for all sufficiently large orders. Every proposal is therefore below two as required. Since $Th^2=128L$, $J_T$ forces $\max_j\delta_j\le(12d)^2e^{-32L}$ and the [same final rounding](../hs-lift/quotient.md#spending-the-directions) gives the sharp peak. The term lists, steps and preliminary calls cost $\widetilde O(md)$ with all setup counted. For example the preliminary calls per target vector have one input and there are only $m\,\mathrm{polylog}(d)$ of them including all steps. If a final bank would exceed $d$, or at bounded orders, use the [scan](../kh-sprint-2026-12-19/h1/scan.md) within this budget.

## Relation to the proposed parameters

Pro's original §5 proposal kept the partitions. With $q$ a prime between $\lceil L^7 B^2\log_2 d\rceil$ and twice that value, the [collision calculation](../hs-lift/quotient.md#controlling-the-affine-offsets) gives collision fraction at most $p=L^{-7}B^{-2}$. Removing each coordinate above $\sqrt p$ in an extra peak test costs at most $1/p$ extra tests per label. The offset error is $O(\lambda B\sqrt p+\lambda^2 p)=O(L^{-3})$, the pure excess $O(q\eta)$ and $D^2=O(LqB^2)$. With $h=L^{-6}B^{-2}$ and $\eta=L^{-14}B^{-4}$ the same summation gives $O(L^{-1})$ mean excess over all rounds and $O_b((\log L)/L)$ comparison cost. For the smaller cap refine the bins by the $r$ classes, use $\sqrt{rq}$ normalization including empty intersections, and replace $q$ by $rq$ in the costs. Collisions only decrease. Taking $h^2=L^{-13}B^{-4}$ and $\eta=L^{-15}B^{-4}$ absorbs the extra factor. The single-row argument above replaces this use of collision bounds.
