# Other tests from the independent assessment

ChatGPT 6.3 Pro proposed the input, batch and comparison arguments below in §§2–4 of HS-lift-assessment.md. This is the project derivation with the hypotheses used here. See [the opening record](../../records/07987563-9450-40fa-8c74-992329f1aaf8.md) for the evidence revision, [alignment](align.md) for §1 and [offsets](offset.md) for §5. Costs here are deterministic scalar probes with computation free, including the choice of future reads. Write $F(t)=\log^2 t/\log\log t$ for large $t$. The table is a raw sign Hadamard of dyadic order $d$.

## Concentrated inputs and small nonzero fillers

Let $x$ be a unit input, $\Lambda\ge1$ the peak allowance in raw units. Suppose $s\le d/2$ coordinates have magnitude at least $b>0$ and a disjoint half has squared norm $\tau^2$. Put $G=sb/\Lambda$. If a growing dyadic $t$ satisfies
$$
 t^2\le G/128,\qquad 512t^2\tau^2\le sb^2,
$$
then returning a mask costs at least $(d/(8t))\max_S q_0(t,S)=\Omega(d F(t))$. Here $q_0$ asks for a sign word on $S\subseteq[t]$ and its exact product as in the [one-call bound](align.md#what-one-call-already-implies). The last estimate uses the [half-support theorem](../hs-transcripts/spine.md).

Take the least dyadic $W\ge d/s$, $L=d/(Wt)$. We have $s\ge128t^2$ and $L>s/(2t)$. In bins of width $b/(8t)$ form groups of $t$ highs. The incomplete groups lose at most $t(1+8t/b)\le9s/128$ positions. Take $L/4$ complete groups. Give each one a block of $t$ packets of width $W$, using one high at position zero of each packet indexed by $S$. Fill every other private seat from the small pool, which suffices since the total private volume is $d/4$. The remaining positions are public. Use [Walsh inside packets and separate private tables across packets](mass.md#unequal-dyadic-blocks), with an outer Walsh across blocks. This public column placement does not change the physical input.

In a block with group minimum $a$, the signed input to each private slice is $au+e+f$ with $u$ a word on $S$, $\|e\|_1\le b/8$ and $f$ from the fillers. Parseval gives $\sum\|f\|_1^2\le tW\tau^2$. Fewer than $d/(16t)$ slices can have $\|f\|_1>b/4$. On the others a variable integer answer for $u$ forces actual range at least $2b-2(b/8+b/4)>b$. At a fixed transcript the private choices are independent. Their widths add in each inner position of outer row zero, with sum at most $2\Lambda$. Thus at most $2Wt\Lambda/b<4dt/G\le d/(32t)$ additional slices have any variable answer. At least $d/(8t)$ slices have paid their entire $q_0$ cost under independent remaining-depth adversaries. For integer products at these widths use the modular iteration with $\lceil\log_2(2tM+1)\rceil$ calls. This last cost is polylogarithmic for polynomial $M$.

For a normalized indicator on $k\le d/2$ positions at the one-input HS threshold this gives $\Omega(d F(k/\ln d))$ when $k/\ln d\to\infty$. The [different packet sizes](mass.md) allow summing over levels. The [perturbed reporting argument](tail.md) allows larger $\tau$ in some regimes.

## Dense inputs

In decreasing order of magnitudes $v_j$, fix $s\le d/4$ and take one of the following choices of exceptional and ordinary indices.

| Exceptions | Ordinary indices | Separation $R$ |
|---|---|---|
| First $s$ | $d/2+1,\ldots,3d/4$ | $\min(v_s-v_{d/2+1},\max(v_{3d/4},sv_s/d))$ |
| Last $s$ | $d/4+1,\ldots,d/2$ | $v_{d/2}-v_{d+1-s}$ |

If $G=sR/\Lambda\ge d^\gamma$ for a fixed $\gamma>0$, then the lower bound is $\Omega_\gamma(d F(d))$. Use the [one-exception theorem on whole slices](../hs-transcripts/single-defect.md#exact-products-on-most-slices), including its integer replacements. In the first row $R\le\max(2/\sqrt d,\sqrt s/d)$ and the second row gives $R\le2/\sqrt d$ as well. Thus $s\ge G\sqrt d/2$. Take $W$ least dyadic at least $\max(W_0,d/s)$ for that theorem, $D=\lfloor(\log_2 G)/64\rfloor$, $T=2^{8D}$ and $L=d/(WT)$. In particular $\log W=O_\gamma(D)$.

Use ordinary groups of $(W-1)T$ with bin width $cR/(WT^2)$ and exceptional groups of $T$ with bin width $cR/T^2$. Ordinary entries are at most $2/\sqrt d$. Incomplete bins lose
$$
 O(WT+W^2T^3/(R\sqrt d))=o(d),\qquad O(T+T^3/R)=o(s)
$$
respectively, since $W=O(d/s)$ and $T^3\le G^{3/8}$. Take $L/8$ private blocks with one group of each type. For representatives $a,b$ of ordinary and exceptional bins the replacement scale $\rho=\min(|a-b|,\max(a,b/W))$ is $\Omega(R)$, also with $\rho=b$ at $a=0$. Differing integer replacements in an output imply separation greater than $\rho/(8T)$ at the representatives. The true difference changes by at most $4cR/T$. Choose sufficiently small absolute $c$.

A block of positive remaining depth for returning all but a $\zeta$ fraction of slices has more than $\zeta W$ slices with variable replacement outputs at the returned mask. By the same width sum, at most $O_\gamma(T^2\Lambda/R)=o(L)$ blocks can remain, since $T^3/G=o(1)$. Each of the others costs $\Omega_\gamma(WT F(T))$, giving the claim. No common values of $a,b$ across blocks are required.

**Combining the tests.** The project audit found a criterion using only one quantile gap. Write $H=s(v_s-v_{d+1-s})/\Lambda$ and $P=H\sqrt{s/d}$. If $P\ge d^\gamma$ the same lower bound follows. Put $K=\sqrt P$. If the bottom test gives at least $K$ use it. Otherwise the top difference in units $s/\Lambda$ is at least $H-K$. If $sv_{3d/4}/\Lambda\ge K$ use the top test. In the remaining case $sv_{d/2}/\Lambda<2K$. The last half has squared norm at most $2d\Lambda^2 K^2/s^2$, so $s v_s^2/\tau^2\ge P/2$ when the pool is nonzero. Use the first test with $b=v_s$ and $t$ dyadic of order $\sqrt P$ with sufficiently small constant. Since $s\ge H^2\Lambda^2$, $H\ge d^{1/4+\epsilon}$ in particular suffices. For $d/4<s\le d/2$ taking $d/4$ in place of $s$ loses only constant factors. These are lower bounds on some dense inputs. A completely flat vector has zero gap.

## Fewer batches at the older probe budget

Let $g=\ln(3d)$. **Assume** the [counting inputs of the previous tree](../kh-sprint-2026-12-19/h1/catalogues.md#inputs-to-the-count), including the external Blackthorn bounds. Use the first $\lceil4\log_2 g\rceil$ diameter halvings of the [local-count tree](../kh-sprint-2026-12-19/h1/local_tree.md) or stop at uniqueness. These cost at most $O(d^2\log\log d/\log d)$ in total. The surviving fractional Hamming diameter is now at most $p=g^{-4}$.

While $p\ge1/d$, the [cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md) centered at any survivor gives log count $O(d^2p^2\ln^2(e/p))$. A list of $k$ independent uniform probes misses a pair at distance above $p^{3/2}$ with probability at most $\exp(-kp^{3/2})$. Union over pairs and find by enumeration a separating list of size $O(1+d^2\sqrt p\ln^2(e/p))$. Ask one batch, then replace $p$ by $p^{3/2}$. Minimum distance $d$ in entries gives uniqueness after $O(\log\log d)$ batches. The ratio of consecutive nonconstant terms is at most $(3/2)^2p^{1/4}$. Thus this tail adds only $O(\log\log d+d^2(\ln g)^2/g^2)$ reads. This changes rounds at a large budget, with no fast computation of the lists.

## Two controls for the proposed comparison

Use the [old walk](../hs-lift/quotient.md#scores-of-the-relative-walk) with the [single-word construction](../hs-lift/smooth.md). Here $h=U^{-80}$, $U=LB$, $B=L^b$, $L=\lceil\ln(128d^2)\rceil$, $b\ge1$ fixed, $q\le U^{26}$, $\lambda=\sqrt{2\ln(4md)}$, $m\le d$, $C=\lceil e^4\lambda\rceil$. Write $y_{ij}=\operatorname{atanh}(t_{ij}s_j)$ and $c_i=\prod_j\sqrt{1-t_{ij}^2s_j^2}$ using its truncated $t_{ij}$. The private part of the score is the mean over labels and rows of $c_i\cosh((Ay_i)_p)$. Replace it by
$$
                   m^{-1}\sum_i c_i(1+\|y_i\|_2^2/2).
$$
For the first $\lfloor U^4\rfloor$ steps from zero, this public quantity plus the public survival score determines differences within $O(U^{-252})$ **given legal directions**. The step size matters.

Indeed each proposal changes a projected coordinate by at most $hC\sqrt q(B+U^{-340})+O(h^2q\lambda^2)=O(U^{-66})$, by the loose test on the derivative and the coordinate second derivative bound $O(t_{ij}^2)$ since $|t_{ij}|\le\tanh 2$. The log derivative gives $|\Delta c_i|=O(h\sqrt q\,\lambda^2)=O(U^{-66})$. At step $j$ the projected arguments are $O(jU^{-66})$. Orthogonality integrates the quadratic term exactly, and the remaining cosh derivative is cubic. The difference of the two residuals including $c_i$ is therefore $O(j^3 U^{-264})$. This proves the claim. It buys neither the directions nor the later comparisons.

For the [paired histories](../hs-lift/combined.md#the-experiment), take private size $t$, total order $D\le t\,\mathrm{polylog}(t)$ and two fixed proposals of score at most two. **Only when allowed** by the remaining charge, batch and integer bounds (allow entries through $2t^5+1$), append the $2m$ integer queries obtained by rounding $t^5y_i$ coordinatewise. The vectors have polynomial range. Two product-preserving completions then agree on each unrounded projection to $D/t^5$. Since $\log\cosh$ is 1-Lipschitz, the difference of each proposal score across these completions is at most $2(e^{D/t^5}-1)$. This says nothing about unqueried scalar completions. The narrower family cannot demonstrate opposed preferences at inverse-logarithmic gaps. Use [common acceptable steps](steps.md) and [changing the direction](rechoose.md) to test what disagreement actually costs.
