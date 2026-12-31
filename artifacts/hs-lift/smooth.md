# A fixed smooth weight on the unsigned sum

For an integer $n$, let $r$ be the fractional part of $\sqrt2\,n$ and put
$$
 K(n)=
 \begin{cases}
 \exp\!\big(-1/[r(1-r)]^2\big)&0<r<1,\\
 0&r=0 .
 \end{cases}
$$
The extension to real $n$ is even and $C^\infty$. Every derivative tends to zero at the joins, since any fixed power of inverse distance is dominated by the exponential. This one function works at all orders. There is no threshold, subset of rows, or second vector to specify the weights.

**Sufficient problem.** Supply a raw sign Hadamard $A$ of order $d$ and $n\le d$ integer vectors $x_i$ with entries of magnitude at most $d^{16}$. Fix an integer $b\ge1$, and set
$$
 L=\lceil\ln(128d^2)\rceil,\qquad B=L^b,\qquad U=L^{b+1},\qquad \eta=U^{-300}.
$$
Return one sign word $z$. Writing $Z_i=A(x_i\odot z)$, require
$$
 \|Z_i\|_\infty\le B\|x_i\|_2,\qquad
 \sum_{i,p} K((Ax_i)_p)\left[Z_{ip}^2-(1+\eta)\|x_i\|_2^2\right]\le0.       \tag{1}
$$
The extra condition uses a **single sum**. On a known table it holds simultaneously with the peaks for some word at all sufficiently large orders. The uncentered weighted energy has fair-sign mean $\sum_{i,p} K((Ax_i)_p)\|x_i\|^2$. Markov leaves probability at least $\eta/(1+\eta)$, and all peak failures together cost at most $2nd\exp(-B^2/2)$. Zero mean makes the extra condition automatic.

**Result.** A deterministic $\widetilde O(nd)$ algorithm for (1), charging setup and scalar table reads, implies deterministic $\widetilde O(md)$ [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for every real bank in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). The reduction uses only the original table and order, also for a promise on orders. There is no product assumption. The smooth weight needs two inputs per label to supply the changing energy weights. A [single bit or a piecewise quadratic weight](#one-bit-or-a-piecewise-quadratic-weight) also suffices with more inputs. For the smooth weight one can [reduce the entry bound](#smaller-integers-for-the-smooth-weight) to $d\,\mathrm{polylog}(d)$.

This is conditional. We have no charged solver for (1). The main change from the [magnitude band](quotient.md) is that the size of an integer and its phase can carry different vectors. We can choose the signed direction and the unsigned weight on the very same coordinates.

## Encoding two vectors

Write $K(n)=k(\alpha n)$ for the period-one function above and $\alpha=\sqrt2$. The entire argument also works with $\alpha=1/T$ where $T$ is the least power of two at least $d^2$. Distances between phases are taken modulo one. Work at sufficiently large $d$.

Given $\|g\|_2\le1$, $\|h\|_\infty\le1$ and $d^{-8}\le\gamma\le d^5$, put $R=d^{10}$. In $\widetilde O(d)$ work without table access we can form one allowed integer $x$ such that
$$
 \|x/(R\sqrt\gamma)-g\|_1\le d^{-2},\qquad
 \operatorname{dist}\big(\alpha(Ax)_p-(Ah)_p,\mathbb Z\big)\le U^{-900}
 \quad\text{for every }p.                                                \tag{2}
$$

Use coprime $P,Q$ with $T\le Q\le3T$ and $|\alpha-P/Q|\le Q^{-2}$. In the rational case take $1,T$. For $\sqrt2$ generate $P+Q\sqrt2=(1+\sqrt2)^j$ until $Q\ge T$. The norm $P^2-2Q^2=\pm1$ proves the approximation and gives the inverse of $P$ modulo $Q$ as $\pm P$. The next denominator is $P+Q\le3Q$.

Start coordinate $j$ at $a_j=\lfloor R\sqrt\gamma\,g_j\rfloor$. Add $0\le u_j<Q$ with $P u_j$ congruent to the nearest integer to $Q(h_j-\alpha a_j)$ modulo $Q$. Each phase error is at most $2/Q$, so summing against any signs gives at most $2d/T\le U^{-900}$. Each entry error is at most $Q+1$, and $R\sqrt\gamma\ge d^6$, proving (2) and the size bound. All floors, residues and roundings here use binary searches on polynomial ranges. No unit-cost floor or large-register indexing is assumed.

For the word returned by (1), write
$$
 Y_p(g)=(A(g\odot z))_p,\qquad D_p(g)=Y_p(g)^2-\|g\|^2.
$$
By (2) and the peak in (1),
$$
 |Y_p(g)|\le B\|g\|+U^{-340},\qquad
 \frac{Z_p^2-(1+\eta)\|x\|^2}{R^2\gamma}
       =D_p(g)+O(U^{-300}).                                             \tag{3}
$$
Indeed the normalized signed value changes by at most $d^{-2}$, and both squares use values bounded by $B(1+d^{-2})+d^{-2}$.

## Making an exponential weight

A term has a direction $g$ as above, real $\ell,v$ with $\|v\|_\infty\le2$, and
$$
 t_p=\ell + A_{p0}(Av)_p,\qquad -20\ln d\le t_p\le3\ln d,\quad
 |\ell|\le20\ln d .
$$
Use all rows or prescribe $\rho=\pm1$ and use only $A_{p0}A_{p1}=\rho$. The desired weight $w_p$ equals $e^{t_p}$ on used rows and zero elsewhere. Define $c=e_0$ for all rows and $c=(e_0+\rho e_1)/2$ for the restricted case. Then $(Ac)_p=A_{p0}$ on used rows and zero elsewhere.

Let $\psi=\log k$ on $(0,1)$, $a=U^{-150}$ and $\beta=1/\psi'(a)$. Use (2) with
$$
                  h=(a+\beta\ell)c+\beta v,\qquad \gamma=1 .
$$
On used rows the target phase is $A_{p0}(a+\beta t_p)$. We have $\beta\asymp a^3$ and $|\psi''|=O(a^{-4})$ on $[a/2,2a]$ by differentiation. Hence
$$
 \psi(a+\beta t_p+O(U^{-900}))-\psi(a)
 = t_p+O(a^2\ln^2 d+a^{-3}U^{-900})=t_p+O(U^{-280}).
$$
On unused rows the phase is within $a/2$ of an integer, since $|(Av)_p|\le40\ln d$ there too. At that distance $k/k(a)\le \exp(-2/a^2)\le d^{-100}$ eventually. An extra test for the peak alone uses $h=0$, with the same negligible weight everywhere.

Thus, with common $K_*=k(a)$, every term has
$$
 \left|\sum_{x\text{ for term}}\gamma K((Ax)_p)/K_* - w_p\right|
       \le O(U^{-260}) w_p + O(d^{-5}).                                  \tag{4}
$$
Only one $x$ is needed here. The weaker bounds allow the variants below. The tiny scale $K_*$ cancels analytically. The algorithm never has to estimate a small absolute energy by subtracting two large reported numbers.

Use one call on all terms. For at most $mU^{30}$ terms, including the extra tests with $w=0$, (1), (3) and (4) give
$$
 \frac1{md}\sum_{\text{terms},p} w_pD_p(g)
 \le O(U^{-250})\left(\frac1{md}\sum_{\text{terms},p}w_p +d^{-2}\right).   \tag{5}
$$
Divide (1) by $md R^2 K_*$. Replacing weights costs at most $O(U^2)$ times the errors in (4) since $|D_p(g)|\le O(U^2)$. In particular all additive errors cost $O(U^{32}d^{-5})$. All coefficients are nonnegative before replacing weights, so the error in (3) is charged to their total.

## Two uses in the walk

Use the [relative walk and its notation](quotient.md#scores-of-the-relative-walk). For clarity, normalize inputs to $u_i$ or zero and set $\lambda=\sqrt{2\ln(4md)}$. Use $t_{ij}=\tanh(\lambda u_{ij})$ if $|\lambda u_{ij}|<2$ and zero otherwise. At position $s$ put
$$
 y_{ij}=\operatorname{atanh}(t_{ij}s_j),\qquad
 c_i=\prod_j\sqrt{1-t_{ij}^2s_j^2},\qquad
 F=\frac1{md}\sum_{i,p}w_{ip},\qquad
 w_{ip}=c_i\cosh((Ay_i)_p).
$$
We need only states with $F+J\le2$, where $J$ is the public nonnegative survival score. For $m\le d$, $c_i\ge1/(4md)$, $\|y_i\|_\infty\le2$ and $|(Ay_i)_p|\le10\ln d$ eventually, as in that walk. Each weight is the sum of two exponential terms with $\ell=\ln(c_i/2)$ and $v=\pm y_i$. In particular $e^{t_p}\le 2md$, so both terms meet all range bounds. The factor $A_{p0}$ in $t_p$ merely exchanges the two terms in some rows.

**Comparing proposals.** Give the first score sign $\zeta=+1$, the second $\zeta=-1$. Include their terms and represent $J$ by a constant term with $\ell=\ln(mJ)$ and $v=0$, dropping it if $mJ<d^{-3}$. For each term use both restrictions $\rho=\pm1$ with directions
$$
                    g=(e_0+\rho\zeta e_1)/\sqrt2.
$$
On every used row $D_p(g)=\zeta z_0z_1$. Thus (5) gives
$$
 z_0z_1\big[(F_1+J_1)-(F_2+J_2)\big]\le O(U^{-250}).
$$
Keep the first if $z_0z_1=1$, the second otherwise. We never evaluate $F$.

**Choosing directions.** For arbitrary $\|f_i\|\le1$ use both exponential terms for label $i$ on all rows with $g=f_i$. Add any needed peak tests. Since $F\ge1/(4md)$, (5) gives one word satisfying
$$
 \frac{\sum_{ip} w_{ip}D_p(f_i)}{\sum_{ip}w_{ip}}\le O(U^{-250}),
 \qquad |Y_p(f_i)|\le B\|f_i\|+U^{-340}.                                \tag{6}
$$

Here is how these bounds fit the [affine offsets](quotient.md#controlling-the-affine-offsets). Use its $q\le U^{26}$ partitions into $q$ bins with pair collision fraction at most $U^{-24}$. For each partition and bin $G$ apply (6) to $f_i=v_i1_G$, where $v_i$ is the walk's coefficient vector, with the same tests removing each entry above $U^{-12}$ in magnitude, at most $U^{24}$ extras per label. Use the single direction $\sqrt q\,1_G z$ from this call. The pure $v_i$ excess after averaging costs $O(qU^{-250})$, since the bin average cancels $q$ in the squares. The average absolute projection on the bin of a position excluding that position is bounded by $2B U^{-12}+U^{-12}+U^{-340}$ by the collision and removal argument there. Multiplying by twice the offset's $\ell_1$ norm, at most $2\lambda$, bounds its mixed terms. The pure offset costs at most $\lambda^2 U^{-24}$. This gives exactly the hypotheses of [the last step of the walk](quotient.md#spending-the-directions), including its peak $U^{23}$ and mean excess $O(U^{-4})$.

In detail, that step uses both orientations with step size $U^{-80}$ for $\lceil128LU^{160}\rceil$ rounds. There are only $2q^2$ proposals per round here, so the total comparison loss is $O(LU^{160+52-250})=o(1)$. Its score induction keeps every proposed score below two, justifying the ranges above. Its final rounding gives
$$
          \|A(u_i\odot s_{\rm final})\|_\infty\le\lambda .
$$
This is the sharp bound after normalizing the table. All term arrays and the public scores cost $\widetilde O(md)$ including every round. The number of physical inputs in any call, even in the variants below, is at most $mU^{320}$ eventually. If this exceeds $d$, or at bounded orders, use the [full scan](../kh-sprint-2026-12-19/h1/scan.md) within the stated budget. Otherwise charge every call from scratch.

## One bit or a piecewise quadratic weight

Either of the following fixed functions of the phase works in place of $k$ in (1). Put $u=\operatorname{dist}(r,\mathbb Z)-1/4$.

* Take $k(r)=1_{\{u\ge0\}}$. Either value is allowed independently at each tie $u=0$. With this convention, for $\alpha=1/T$ one can take just the low bit of $\lfloor (|n|+T/4)/(T/2)\rfloor$ at unsigned sum $n$.
* Take $k(r)=0$ for $u\le0$, $u^2$ for $0\le u\le b_0$, $2b_0^2-(u-2b_0)^2$ for $b_0\le u\le 2b_0$, and $2b_0^2$ above, where $b_0=1/16$. This is $C^1$ and makes the mixed statistic piecewise quartic in the two responses.

We only need to redo (4). Let $\Delta=U^{-280}$ and $\theta=U^{-2}$. Partition an interval from $-6\ln d$ to $4\ln d$ into intervals of length $\Delta$, rounding endpoints outward to the grid. For each interval $(j\Delta-\Delta,j\Delta]$ use
$$
 h=(1/4+\theta(\ell-j\Delta))c+\theta v,\qquad
 \gamma=\int_{j\Delta-\Delta}^{j\Delta} e^x\,dx
       = e^{j\Delta}-e^{j\Delta-\Delta}.
$$
These coefficients lie in $[d^{-8},d^5]$ eventually. Use the same $g$ throughout. Unused phases and peak-only phases give zero. On used rows $u=\theta(t_p-j\Delta)+O(U^{-900})$, of magnitude below $1/16$. In the two cases take $K_*=1,2\theta^2$, respectively. The resulting sum in (4) approximates
$$
 \int_{\mathbb R} e^x H(t_p-x)\,dx=e^{t_p},\qquad
 H(y)=1_{\{y\ge0\}}\quad\text{or}\quad H(y)=(y_+)^2/2.
$$
Indeed each sampled value after normalization lies between the values at $t_p-x\pm2\Delta$ throughout its interval, by monotonicity. The two full integrals are $e^{t_p\pm2\Delta}$. The upper tail vanishes and the lower omitted tail is $O(d^{-6}\ln^2 d)$ by the stated range of $t_p$. This proves (4) using $O(U^{281})$ inputs per term, retaining the inverse-log slack in (1).

For example take raw Walsh of order four, $T=16$ and $x=(19,-14,0,0)$. The magnitudes are $5,33$ on rows with equal, opposite first two entries respectively. The bit selects precisely the equal rows. There the squared excess is $-532 z_0z_1$. Replacing $-14$ by $18$ preserves the phases and changes that excess to $684 z_0z_1$. This separates the comparison sign from the choice of rows. Ordinary parity of the sum alone cannot do this. Every row has the same parity, so by orthogonality the extra inequality is automatic.

## Smaller integers for the smooth weight

For $k$ smooth as at the start we may require only $|x_{ij}|\le dU^{1500}$, in particular $d^{1+\epsilon}$ for any fixed $\epsilon>0$ at sufficiently large orders. Use $\alpha=\sqrt2$ or now $\alpha=1/T$ with $T$ the least power of two at least $\sqrt d\,U^{1000}$. Let $R=\lceil\sqrt d\,T U^{400}\rceil$, $\varepsilon=U^{-350}$. All $\gamma$ are one. We replace (2) using the loose part of (1) on one vector at a time.

First choose two increments per coordinate in the same construction. Take $\lfloor Q(h_j-\alpha a_j)\rfloor\pm2$ as the target residues before inverting $P$. Their actual phase errors $e_j^-,e_j^+$, with the corresponding integer subtracted, bracket zero in $[-4/T,4/T]$ because $|(\alpha-P/Q)u_j|\le1/Q$. Let $w_j=e_j^+-e_j^-$ and write $e_j^-+\xi_jw_j=0$ with $0\le\xi_j\le1$. Round each $\xi_j$ to a dyadic of denominator $2^l$ with $l=\lceil2\log_2 d\rceil$, then remove the binary places from least to most significant. At place $j'$ round each current odd numerator up or down by one using a loose word on the integer vector
$$
             \operatorname{round}(dT w_j)\,1_{\{\text{current numerator odd at }j\}} .
$$
Its entries are at most $8d+1$. Consequently the resulting change in the transformed errors is at most
$2^{-j'}(B(8d+1)\sqrt d+d)/(dT)$ in peak. The initial dyadic approximation costs at most $8/(dT)$. Summing gives $O(B\sqrt d/T)\le U^{-900}$. We have chosen one increment per coordinate with the needed phase guarantee. Also
$$
         \|g-x/R\|_2\le (Q+1)\sqrt d/R\le\varepsilon .
$$

A small Euclidean error by itself would allow an excessive signed projection. For each primary target $g_0=g$ encode $x_0$ this way, and successively set
$$
         g_{j+1}=(g_j-x_j/R)/\varepsilon,\qquad
         \text{encode }g_{j+1}\text{ with phase target zero}.
$$
Stop after $l$ additional encodings. All these targets have norm at most one. Include their vectors in the **same final call** as the primary tests. The peak guarantee on that word and the telescoping expansion give
$$
 |Y_p(g)-Z_{0p}/R|
 \le B(1+\varepsilon)\sum_{j=1}^l\varepsilon^j+\sqrt d\,\varepsilon^{l+1}
 \le U^{-340}/2 .
$$
Together with the norm error this proves (3) for each primary test. Every auxiliary weight divided by $K_*$ is at most $d^{-100}$, and its normalized signed square and baseline are $O(U^2)$, so their whole contribution fits the additive error in (5). The separate preliminary calls only choose the phases and impose no requirement on the final word. All entries meet the new bound and all costs remain near-linear.

The open step is to find the common word for a single fixed weight at this cost. Even the smooth version uses **relative** accuracy on potentially very small total weight. An absolute error measured against the energy on all rows would overwhelm the comparison.
