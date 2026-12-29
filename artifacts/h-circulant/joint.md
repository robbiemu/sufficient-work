# Choosing Fourier phases with the bank in view

An orthogonal circulant chosen in advance can [fail even on one input](skew.md). Here we choose the Fourier endpoints **after** receiving the bank. This permits a positive result in the original input order. The output represents the matrix by its first column.

Let $1\le m\le d$. Suppose a supplied length-$d$ sign word has sampled Fourier error $\epsilon$ as in [the phase construction](phase.md) and $\epsilon\ln\ln d=o(1)$ along the family. For all sufficiently large $d$, given the word and $m$ real vectors $x_i$, deterministic $\widetilde O(md)$ exact-real work suffices to produce a real orthogonal circulant $Q$ and **one** sign mask $s$ satisfying
$$
 \max_{p,j}|\sqrt d\,Q_{pj}-a_{p-j}|=O(\sqrt{\epsilon\ln\ln d}),\qquad
 \|Q D_s x_i\|_\infty\le
 (\lambda-1/(4\lambda))\|x_i\|_2/\sqrt d,\qquad
 \lambda=\sqrt{2\ln(4md)}. \tag{1}
$$
There is no permutation. The [conditional premise](phase.md#what-is-conditional) gives suitable words in all sufficiently large dimensions. No bound for generating a word is included. The near-linear bound uses the [exact-real arithmetic model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), with very large integers and powers of logarithms. For an exact sign Hadamard take $Q=C$ and use [the selector](selector.md) directly. The remaining argument is for $\epsilon>0$.

The issue is to make the row variances in [selector condition (2)](selector.md#a-second-data-dependent-criterion) behave like those of a sign table. Merely bounding every entry separately loses a factor depending on the largest relative error. We work with the sum of the variance penalties, pay for their fluctuations using the fourth-order gain in that selector, and protect the entries by a separate bound. A quadratic form with the diagonal removed will be useful because its average increment under independent signs is zero.

## The rational phase map

Set $L=\lceil\log_2(8d)\rceil$. In relative units the ideal first column from [the two endpoints](phase.md#put-two-endpoints-on-each-fourier-circle) is
$$
 c_*+B_*z,\qquad z\in\{-1,1\}^{\lfloor(d-1)/2\rfloor}.
$$
Here $c_*$ comes from the scaled word and the real-mode correction. For one representative of each conjugate pair,
$$
 (B_*)_{jk}=\frac2{\sqrt d}\operatorname{Re}
 \left(i v_k \sqrt{1-r_k^2}\ \omega^{-kj}\right).
$$
Take $e$ as in the [charged construction](phase.md#a-charged-construction-for-arbitrary-lengths), so $\epsilon\le e\le2\epsilon$. Choose a dyadic power $\Delta$ with $8\sqrt e\le\Delta<16\sqrt e$. The Gram gap ensures $e\ge1/(3d)$. We have $\Delta^2\ln L=o(1)$.

Use rational approximations $c,B=\Delta R$ with entry errors below $d^{-10}$, $\|R\|_{2\to2}\le1$ and $|R_{jk}|\le1/\sqrt d$. Indeed the exact $B_*/\Delta$ has slack by a factor of at least two for both bounds. The dyadic chirp construction in the phase proof suffices. For $c$ evaluate only the scaled base word and the at most two real modes, then round. Use a common power-of-two grid with $O(\log d)$ bits, for instance the coarsest grid allowed in that construction. Pad with zero columns to $d$ sign variables. The map $B$ and its **entrywise square** have near-linear circuits. For the square expand the real part squared as $(|w|^2+\operatorname{Re}w^2)/2$. The complex entry $w$ is a product of an input factor, a difference-indexed chirp, and an output chirp. Both the squared and modulus-squared products retain this factorization even for the rational chirps.

Round the input factors and chirps **before** multiplying the three factors to form the map. Rounding the entries of the resulting dense matrix separately could destroy the circuit for its entrywise square.

The following two estimates use the near-isometry of the original sign word.
$$
 \|c-a\|_\infty=O(e),\qquad
 \left\|\left(c_j^2+\sum_k B_{jk}^2-1\right)_j\right\|_2=O(e). \tag{2}
$$
For the second estimate $c_*-a/(1+e)$ has Euclidean norm $O(e)$ since it consists of at most two unit Fourier vectors with coefficients $O(e)$. Its effect on the squared entries is also $O(e)$ in that norm. Squaring the real parts in $B_*$ gives a constant term
$$
 \frac2d\sum_{k\ \mathrm{representative}}(1-r_k^2)
 =1-(1+e)^{-2}+O(e/d),
$$
using $\sum|\lambda_k|^2=d$ for the original Fourier multipliers and omitting at most two real modes. The remaining sum is the real part of a Fourier series with coefficients of size $O(e/d)$ at the doubled frequencies $2k$. Doubling has multiplicity at most two, so Parseval gives Euclidean norm $O(e)$. The rational errors are negligible compared with $e$.

For each row $r=(i,p)$ take the weights $w_{ij}=\lambda^2x_{ij}^2/\|x_i\|_2^2$ from the selector, zero for a zero input. Clip at one and round down on a common dyadic grid of spacing at most $d^{-10}$ with $O(\log d)$ bits. Reindex by the generator position $l=p-j$ and call the resulting vector $u=u_r$. Thus $0\le u_l\le1$, $\sum_l u_l\le\lambda^2\le4L$ and
$$
 \sigma=\sum_l u_l^2\le A_i=\sum_j\min(w_{ij}^2,w_{ij}).
$$
In formulas for a single row we suppress $r$. Put $U=\operatorname{diag}(u)$.

## A potential for a quadratic form

For $z\in[-1,1]^d$ write $D_j=1-z_j^2$, $D=\operatorname{diag}(D_j)$, and define
$$
 H=B^\top U B/2,\quad h_j=H_{jj},\quad J=2(H-\operatorname{diag}(h)),\quad
 g=B^\top U(c+Bz)-2\operatorname{diag}(h)z,\quad
 \nu=\Delta^4\sigma/d.
$$
Thus $J$ is symmetric with zero diagonal. Take $\alpha=32,\ \beta=10^5$ and
$$
 \begin{aligned}
 f(z)&=\tfrac12\sum_l u_l((c+Bz)_l^2-1)-\sigma/768+\sum_j h_jD_j,\\
 P(z)&=f(z)+\alpha\sum_jD_jg_j^2+\beta\nu\sum_jD_j,\qquad
 E(z)=\frac1{md}\sum_r \exp(P_r(z)).
 \end{aligned} \tag{3}
$$
The diagonal correction in $f$ makes $\nabla f=g$ and $\nabla^2 f=J$. The next correction pays for the square of this gradient. The last one pays for the change of the gradient itself.

At zero, (2) and Cauchy–Schwarz give $f(0)\le O(e)\sqrt\sigma-\sigma/768$. Also $\|g(0)\|_2^2\le4\Delta^2\sigma$ for large $d$. Thus $P(0)\le O(e)\sqrt\sigma-\sigma/1536\le O(e^2)$ eventually, uniformly in the row. In particular $E(0)\le1+o(1)$.

## One simultaneous step

The step is $z\gets z\pm\gamma v$, where $\gamma=L^{-100}$, $v=M\rho$, and $\rho$ has $d$ signs. Both moves will be in the cube. The two types of $M$ below satisfy
$$
 MM^\top=\operatorname{diag}(b_j^2)-N,\qquad
 0\le b_j\le1,\quad 0\preceq N\preceq I .
$$
In the first stage $b$ indicates live coordinates with $|z_j|<1-L^{-8}$ and $\operatorname{tr}N\le d L^{-20}$. In the second stage $N=0$ and $b_j=\min(1,(1-|z_j|)/\gamma)$. Write $n_b=\sum b_j^2$. Throughout, we maintain $\|Bz\|_\infty\le1/2$. The bounds below are uniform on that region. Constants implicit in $O(\cdot)$ can depend on $\alpha,\beta$.

The following estimates follow from the entry and operator bounds on $R$:
$$
 \begin{aligned}
 h_j&\le\Delta^2\min(2L/d,\sqrt{\sigma/d}/2),&
 \|J\|_{2\to2}&\le2\Delta^2,\\
 \|g\|_\infty&=O(\Delta L/\sqrt d),&
 \|g\|_2^2&=O(\Delta^2\sigma).
 \end{aligned}
$$
Here $2h_j=\sum_l u_l B_{lj}^2$. For $g$ use $|c_l+(Bz)_l|\le3$ and $\sum h_j^2\le\Delta^4\sigma/4$. We will bound
$$
 \|Jv\|_2^2\le R_v:=2\Delta^2\sum_l u_l^2(Bv)_l^2+2\nu\|v\|_2^2. \tag{4}
$$
This follows by splitting $Jv=B^\top U Bv-2\operatorname{diag}(h)v$. For independent signs $\rho$ the expectation of $R_v$ is at most $4\nu n_b$ since each $\mathbb E(Bv)_l^2\le\Delta^2n_b/d$.

Set
$$
 G=\nabla P=g-2\alpha(z_j g_j^2)_j+2\alpha J Dg-2\beta\nu z .
$$
We claim
$$
 \sum_j b_j^2 G_j^2\le8\sum_j b_j^2g_j^2+\nu n_b+O(L^{-15}). \tag{5}
$$
Indeed the first two terms together have magnitude at most $(1+o(1))|g_j|$ coordinatewise. For the third use $\|JDg\|_2^2\le4\Delta^4\|Dg\|_2^2$. In stage one the inactive contribution to $\|Dg\|_2^2$ is at most $4L^{-16}\|g\|_2^2=O(L^{-15})$. In stage two $D_j\le2b_j$. For the last term $12\beta^2\nu^2\le\nu$ eventually. Bounding the squared sum of three terms by three times their sum of squares now gives (5). The same estimates without the $b_j$ factors give $\|G\|_2=O(\sqrt L)$.

For the actual sign choice require $|v_j|,|(Rv)_l|\le L^7$ and $|G_r^\top v|\le L^9$ for all rows. Then the average of $\exp(P(z\pm\gamma v)-P(z))$ is at most
$$
 1+\gamma^2\,\mathcal Q_r(v)+O(\gamma^3 L^{75}), \tag{6}
$$
where
$$
 \mathcal Q_r(v)= v^\top H v-\sum_j h_j v_j^2+
 9\alpha R_v-\tfrac\alpha2\sum_j g_j^2v_j^2-\beta\nu\|v\|_2^2+(G^\top v)^2.
$$
To verify this, put $w=Jv$. The coefficient of the second power of the step in $f$ is $v^\top Jv/2$. From the gradient correction the coefficient divided by $\alpha$ is
$$
 \sum_j(D_jw_j^2-4z_jv_jg_jw_j-v_j^2g_j^2)
 \le9\|w\|_2^2-\tfrac12\sum_jv_j^2g_j^2 .
$$
Use $4|xy|\le8x^2+y^2/2$ and (4). The remaining correction contributes $-\beta\nu\|v\|^2$. The exponential adds $(G^\top v)^2/2$, rounded up in (6). For an explicit remainder check, $\|w\|_2^2\le R_v=O(L^{15})$, $\|g\|_2^2=O(L)$ and $\|v\|_\infty\le L^7$. The quadratic coefficient is $O(L^{15})$, the cubic is $O(L^{22})$ by bounding $\sum |z_jv_j|w_j^2$ and $\sum v_j^2|g_jw_j|$, and the quartic is $O(L^{29})$ by bounding $\sum v_j^2 w_j^2$. Multiplication by the corresponding powers of $\gamma$ and the scalar exponential expansion give the stated remainder.

With independent signs the expectation of $\mathcal Q_r(M\rho)$ is $O(L^{-15})$ **from above**. The first two terms would cancel for $N=0$, and lose at most $\|h\|_\infty\operatorname{tr}N$ since $H\succeq0$. Use (4) and (5) for the positive terms. Losing the diagonal part of the two negative terms costs at most $(\alpha\|g\|_\infty^2/2+\beta\nu)\operatorname{tr}N$. All trace losses together are $O(L^{-18})$. The remaining terms are bounded above by
$$
 (36\alpha+1-\beta)\nu n_b+(8-\alpha/2)\sum_j b_j^2g_j^2+O(L^{-15}),
$$
as required. The expectation calculation uses only quadratic forms. We will choose a single direction matching or beating the **weighted total** of these expectations and those for the auxiliary potentials. The caps in (6) are only needed for this chosen direction.

## Protecting the entries

**First stage.** Start at zero. Keep the live set $F=\{j:|z_j|<1-L^{-8}\}$, never moving a frozen coordinate in this stage. Write each row of $Rz$ as $y_l+u'_l$, both initially zero. Accumulate changes in $y_l$ until the first crossing $|y_l|\ge10^4\sqrt{\ln L}$, including the crossing step. Mark that row permanently for this stage, then accumulate subsequent changes in $u'_l$. Write $I$ for the set of marked rows. Take
$$
 M_{F,F}=(\mathrm{Id}-R_{I,F}^\top R_{I,F})^{L^{10}}
$$
and zero elsewhere. This is a contraction, identity on the kernel inside $F$, so the rank loss in $MM^\top$ is at most $|I|$. As in [the balancing proof](balance.md#halve-the-live-set), $\|R_{I,:}M\|_{2\to2}^2\le L^{-10}$ by maximizing $t(1-t)^{2L^{10}}$ on $[0,1]$. All rows of $RM$ have squared norm at most $|F|/d$.

Let $\Xi$ start at zero and increase by $\gamma^2|F|/d$ per step. With $\theta=\sqrt{\ln L}$ and step count $t$ use
$$
 E(z)+\frac1{1000}\left[
 1-\|z\|_2^2/d+\Xi/2+
 \frac1d\sum_{l,\pm}\left(
 e^{\pm\theta y_l-2\theta^2\Xi}+
 e^{\pm4L u'_l-32L^2t\gamma^2L^{-10}}\right)\right]. \tag{7}
$$
Stop this stage when $|F|\le d/L^3$. Allow up to $5000 L^3/\gamma^2$ steps. The potential starts at most $1.005+o(1)$. While it is at most $1.05$, $\Xi\le2100$. Each marked row contributes at least $L^{5800}/(1000d)$, hence $|I|\le d L^{-20}$ for large $d$. No $|u'_l|$ can reach one since the leakage discount exponent is bounded in magnitude by $160000L^{-5}$ and $4L-\ln d$ diverges. The first crossing overshoots by at most $\gamma L^7$. Consequently $\|Rz\|_\infty\le10^4\sqrt{\ln L}+2$ and $\|Bz\|_\infty=o(1)$.

Here is the induction that maintains these bounds. For either exponential counter with slope $a$, row increment $\gamma w$, and variance allowance $q$ equal to $|F|/d$ or $L^{-10}$, the average multiplier is at most $1+\gamma^2a^2(w^2-q)$. This follows from the same cosh and discount inequalities as in the balancing proof, using zero increment for the inactive counter. The expectation of $w^2$ for independent sign directions is at most $q$. The energy and clock have average change $\gamma^2(|F|/2-\|v\|^2)/d$, nonpositive in expectation until stopping since $\mathbb E\|v\|^2\ge|F|-|I|$. Both proposals stay in the cube by the cap on $v$. Choose a direction as specified after (6), then the better global orientation. The potential increases by at most $O(\gamma^2L^{-15}+\gamma^3 L^{75})$ per step. Summing to the step limit gives $o(1)$, closing the induction. If the live count never fell to the target, $\Xi$ would reach at least 5000. Thus the stage ends as required.

**Second stage.** Put $z^0$ equal to the point just obtained, $V(z)=\sum_j(1-z_j^2)$ and $\mu=128L^2/d$. We have $V(z^0)\le d/L^3+2d/L^8$. Use the second-stage $b$ defined above and $M=\operatorname{diag}(b)$, now moving every nonendpoint coordinate. Restart the time counter and take $32L/\gamma^2$ steps. Replace the entire bracket in (7) by
$$
 \frac1d\sum_{l,\pm}\exp\left(\pm4L(R(z-z^0))_l+\mu(V(z)-V(z^0))\right)
 +\frac{(1-\gamma^2/2)^{-t}}d\sum_j\sqrt{1-z_j^2}.
$$
The replacement starts at most three. While the total is at most 1.10, each $|(R(z-z^0))_l|<1$ by $\ln(1100d)+\mu V(z^0)<4L$. Thus the required bound on $Bz$ persists. For a row of either orientation the linear increment divided by $\gamma$ is $G'v$ with $G'=\pm4L R_{l,:}-2\mu z^\top$. Its expected square is at most $q=\mu n_b$ by $32L^2/d+8\mu^2\le\mu$. Enforce $|G'v|\le L^9$. The average increase of the row exponential is bounded by its old value times $\gamma^2e^{-\gamma^2 q}((G'v)^2-q)$, as in [two-way rounding](permutation.md#simultaneous-two-way-choices). The square-root term has nonincreasing average for each direction by [the boundary-step calculation](balance.md#finish-without-a-large-boundary-error). The same direction and orientation rule gives total increase $o(1)$ by (6), so the induction closes again.

At the last step the sum of square roots is at most $1100d e^{-16L}<d^{-10}$ for sufficiently large $d$. Rounding to the nearest signs changes $z$ by at most that much in $\ell_1$. In particular $E(z)\le1.10+o(1)$ after rounding. For this last assertion one can discard the nonnegative corrections in (3) before rounding, then use $\sum u_l\le4L$ and the uniform bounds on $c+Bz$ and $B$ for the change in the remaining sum.

## Returning to the exact transform

Use the chosen signs and [the squared Cayley calculation](phase.md#exact-orthogonal-output). The resulting first column times $\sqrt d$ differs from $q=c+Bz$ by $O(d^{-9})$ per coordinate, including the approximation of the sign circuit. Since $\|Rz\|_\infty=O(\sqrt{\ln L})$, the entry estimate of (1) follows and $b'_{pj}=dQ_{pj}^2-1=o(1)$ uniformly.

For each $(i,p)$ the difference between the exponent of [selector condition (2)](selector.md#a-second-data-dependent-criterion) for $Q$ and $P_r$ at the chosen signs is at most
$$
 o(1)+\tfrac12\|b'\|_\infty A_i-A_i/384+\sigma/768\le o(1),
$$
where the maximum here is over entries. Indeed the dyadic rounding of the clipped weights costs $O(d^{-9})$ and undoing the clipping adds total weight at most $A_i$. Thus the selector test is at most $1.10+o(1)<5/4$. Use the real-circulant selector to obtain the input mask. This gives (1) without adjusting the input order. For an exact sign word no rounding of the Fourier phases is necessary.

## Implementation of a direction

We give the details because explicitly forming the $md$ gradients of length $d$ or applying the restricted matrix separately to all of them would lose the time bound. All uses of expectation above specify the quadratic target of one deterministic merge. There is no sampling.

Use the [common-direction operation](balance.md#the-direction-operation) with the following rows as functions of $\rho$. Set the padded row count to $(m+4)d$ and $L_0=\lceil\ln(64(m+4)d)\rceil$. Only the later projection in the separate balancing theorem needs a polylogarithmic row factor.

* the coordinates of $M\rho$ and $RM\rho$,
* $G_r^\top M\rho/L^2$ for all $md$ rows,
* in stage two also $G'M\rho/L^2$ for both orientations of the auxiliary rows.

All these coefficient rows have norm at most one for large $d$. The cap from that operation is $O(L^5)$ because $m\le d$. This implies all required pointwise caps. The signed quadratic target is the sum from (6) with weights $e^{P_r}/(md)$, plus the corresponding auxiliary terms of (7) or its replacement, with their stated weights. Terms constant in the direction can be dropped. It is a signed weighted sum of squares of the displayed rows. Indeed $v^\top H v=\sum_l u_l(Bv)_l^2/2$, (4) uses only $(Bv)_l^2$ and $v_j^2$, and $Bv=\Delta Rv$. The squared gradient rows undo their scaling in the weights. Independent signs give the sum of the resulting weighted squared row norms. It is enough to evaluate this signed objective on block energies at each reversal in the merge. The capped and rough-signing parts use only unweighted block queries.

### Constructing all gradient codes together

Use the CRT procedure from the [third draft](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) with one residue per $(i,p)$ and clear common denominators. A packed vector of length $d$ holds $md$ different length-$d$ vectors, one in each residue. Addition and coordinatewise multiplication implement those operations simultaneously in every residue. Keep one known denominator per array, multiplying numerators to align denominators at sums. A shared rational linear map acts on these vectors by one application of its circuit to the packed integers followed by multiplication by its known denominator. Internal constants can be irrational since the rational output map is exact.

The following construction works for any sufficiently large choice of moduli.

1. Form the packed vector whose component $l$ encodes $(u_{ip,l})_{i,p}$. For each $i$, convolve its rounded clipped weights with its length-$d$ block of row idempotents, reversing indices as needed to obtain the sum of $E_{ip}u_{ip,l}$ over $p$. Add over $i$. This costs $\widetilde O(md)$.
2. Compute packed $h$ using the transpose of the entrywise square circuit of $B$. Compute $g$ by multiplying packed $u$ pointwise by the shared vector $c+Bz$, applying $B^\top$ once and subtracting the diagonal term. Obtain $\sigma$ by summing packed squares. Apply $J$ to any packed vector $w$ by applying $B$, multiplying pointwise by packed $u$, applying $B^\top$ and subtracting $2\operatorname{diag}(h)w$. This also constructs $G$ using only a constant number of packed operations and broadcasts. Applying $M^\top$ gives the column codes required for the gradient rows. Formula (3) uses the same operations and reductions over coordinates. Decode its $md$ values **before** computing real exponential weights.
3. For each block query apply the draft's polynomial evaluation and centered decoding to the packed column codes. The shared maps $M,RM$ and the auxiliary gradients are ordinary linear circuits of near-linear size and have their own block queries. In particular one can retrieve the $d$ rational sums of signed block squares for $v$ and $Rv$ separately. For the signed objective multiply these two arrays componentwise by the packed coefficients from (6) and sum over coordinates. Decode the $md$ results and combine them with the gradient block energies and the real exponential weights. No multiplication of packed codes by a row-specific irrational weight is used. This computes either proposed energy at a merge, which suffices since the two proposals average to the previous energy for each square.

### Denominators, ranges and running time

Restriction, transposition and $L^{10}$ successive applications implement $M$ in $\widetilde O(d)$ operations. If $R$ has denominator $D_0$, then $D_0^{2L^{10}}$ suffices for the first-stage $M$. The coordinates of $z$ then have common denominator $L^{100}D_0^{2L^{10}}$. Boundary moves in stage two preserve it because each increment is a signed $\gamma$ or a signed distance to an endpoint. The diagonal $M$ in that stage thus has a short common denominator too. All arrays above have polylogarithmic denominator bit length. The slopes $4L$ and $\mu$ in the second stage are rational. The first-stage slope $\sqrt{\ln L}$ enters only the real weights and counter tests.

For clarity, choose each prime power greater than twice an advance bound on **decoded numerators**, including block sums of every degree used by the direction operation. Such a bound has polylogarithmic bit length. Start with the grid denominators above and entry bounds $O(L)$ for $u,c,B,R,z$ and $M$. Propagate magnitude bounds by adding at sums, multiplying at products, and charging $d$ times the entry bound at a matrix application. Propagate the numerator bounds using the corresponding common denominators. The packed formulas have constant product depth before the block powers, which have polylogarithmic degree. The two arrays of block energies used in step 3 have known denominators, obtained by squaring the respective common matrix denominators. They can be supplied as integer numerators by their own queries.

One may keep the idempotents and all intermediate codes unreduced. With modulus product $Q_0$, each initial code is bounded by $Q_0$ times a number of polylogarithmic bit length. Each rational map with denominator cleared increases the bound by a factor of polylogarithmic bit length, by the exact output representation. Only a constant number of packed products precede the block powers. The final bit length is therefore $O((1+\log Q_0)\operatorname{polylog}(4d))=\widetilde O(md)$ even with the powers. Product-tree construction and decoding with comparison division take $\widetilde O(md)$, including reduction at the root. This argument concerns the arithmetic model, without a word-size cost claim.

There are polylogarithmically many block queries per step and steps in total. Evaluating the two orientations uses (3) and ordinary matrix applications within the same charge. This proves the runtime claim. The large exponents, in particular $L^{200}$ in the step counts, preclude interpreting it as a practical calibration timing.
