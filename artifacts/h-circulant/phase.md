# From a flat sign word to an exactly orthogonal circulant

For a sign word $a$ of length $d$, write $C$ for circular convolution by $a/\sqrt d$. Use the negative-exponent unnormalized DFT, with $\omega=e^{-2\pi i/d}$. Define
$$
 \lambda_k=\frac1{\sqrt d}\sum_j a_j\omega^{kj},
 \qquad \epsilon=\max_k\big||\lambda_k|-1\big|.
$$
For $\epsilon\le1/2$ there is a **real orthogonal circulant** $Q$ with
$$
 \|Q-C\|_{2\to2}=O(\sqrt\epsilon),\qquad
 \max_{i,j}|\sqrt d\,Q_{ij}-a_{i-j}|=O(\sqrt\epsilon). \tag{1}
$$
Indices are cyclic. Given the word, one can produce the first column in deterministic $\widetilde O(d)$ operations in the [project's exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex). This charge includes constructing the phase circuit. The [balancing argument](balance.md) uses very large registers. There is no fast word generator assumed or proved here.

## What is conditional

Assume **only the conclusion of [Eriksson v1, Theorem 1](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf#page=1)** from the Christmas paper. For each sufficiently large odd $N=2m+1$ take a sign word on $-m,\ldots,m$ with $a_{-j}=(-1)^j a_j$ and
$$
 \sup_{|z|=1}\left|\frac{|\sum_j a_jz^j|}{\sqrt N}-1\right|
 \le \eta_N=\exp(-c\sqrt{\log\log N})
$$
for some absolute $c>0$. This is a premise, with [source pin](../h-followup/verification.md). The continuous bound implies the sampled one. For even $d$, take $N=d-1$, shift the exponents to $0,\ldots,N-1$ and append either sign. Triangle and reverse triangle give
$$
 \epsilon\le\eta_N\sqrt{N/d}+1/\sqrt d+1-\sqrt{N/d}.
$$
Sampling only at the original $N$ roots would not justify resampling at the $d$ roots.

It follows from (1) that in **every sufficiently large dimension** the relative entry deviation of an orthogonal circulant tends to zero, with bound $O(\exp(-c'\sqrt{\log\log d}))$ for some $c'>0$. The signs agree with the input word once the bound drops below one. This yields the property asked for in [Jaming and Matolcsi, Problem 1.4](https://math.bme.hu/~matolcsi/45onflatorthogonalmatrices.pdf#page=2), conditionally. There is no priority claim. The qualitative implication works with any all-length ultraflat premise, including the statement of the [earlier Littlewood preprint](https://github.com/openai/math/tree/main/preprints/Ultraflat-real-Littlewood-polynomials-October-5-2026).

## Why adjust the phases?

As in [A Note on Approximate Hadamard Matrices](https://arxiv.org/abs/2402.13202), the Fourier basis diagonalizes $C$, giving singular values $|\lambda_k|$. Applying $C$ to both sides of a dot product changes it by at most $(2\epsilon+\epsilon^2)\|x\|_2\|w\|_2$. Applying $C$ and $C^{-\top}$ preserves it exactly, but controls the inverse only in operator norm. Ordinary polar normalization gives an orthogonal matrix within $\epsilon$ in operator norm. It can lose entrywise flatness, as [the perturbation below](#a-small-change-that-breaks-polar-normalization) shows.

A sign Hadamard would require every $|\lambda_k|=1$. At DC this forces $d$ to be an integer square. For odd $d>1$, two distinct sign rows cannot even be orthogonal. At $d=4$ the word $(1,1,1,-1)$ has zero cyclic autocorrelations at every nonzero shift, so $Q=C$ works exactly.

## Put two endpoints on each Fourier circle

Return $C$ itself if $C^\top C=I$. Otherwise $2\epsilon+\epsilon^2\ge1/d$ since a nonzero off-diagonal entry of the Gram matrix has magnitude at least $1/d$. Fix any $\epsilon\le e\le 2\epsilon$ and put $r_k=|\lambda_k|/(1+e)$ and $v_k=\lambda_k/|\lambda_k|$. On one frequency from each nonreal pair choose
$$
 u_k=v_k\big(r_k+i s_k\sqrt{1-r_k^2}\big),\qquad
 u_{d-k}=\overline{u_k},\qquad s_k\in\{-1,1\}.
$$
At a self-conjugate frequency use $u_k=v_k$. All multipliers now have modulus one. Their inverse DFT gives a real orthogonal circulant $Q_*$. Each multiplier moves by at most $e+2\sqrt e/(1+e)$ since $\sqrt{1-r_k^2}\le2\sqrt e/(1+e)$. Thus the operator bound holds for every choice.

The first column of $Q_*$ equals $a/(\sqrt d(1+e))$ plus two corrections. The at most two real modes contribute at most $4e/((1+e)d)$ per entry. The nonreal modes contribute
$$
 \frac{4\sqrt e}{(1+e)\sqrt d}\,(A s)_j,\qquad
 A_{jk}=d^{-1/2}\operatorname{Re}\big(i v_k h_k\omega^{-kj}\big),\qquad
 h_k=\frac{(1+e)\sqrt{1-r_k^2}}{2\sqrt e}\le1.
$$
The columns of $A$ are orthogonal over the reals with squared norms $h_k^2/2$ by character orthogonality, since no two chosen frequencies are opposites. In particular $A$ is a contraction and $|A_{jk}|\le d^{-1/2}$. A sign vector with $\|As\|_\infty\le K$ for an absolute $K$ gives the explicit bound
$$
 \max_j|\sqrt d\,(Q_*)_{j0}-a_j|
 \le\frac{e+4e/\sqrt d+4K\sqrt e}{1+e}. \tag{2}
$$
For existence alone the square case of [Spencer's discrepancy bound](https://courses.cs.washington.edu/courses/cse525/25sp/525-lecture-12.pdf#page=1) applies to $\sqrt d\,A$ padded with zero columns. This use of discrepancy concerns the choice of Fourier endpoints, independent of the eventual input mask. Opposite choices $s,-s$ give the same guarantee. Their mean is $C/(1+e)$ up to the real-mode corrections.

For example at $d=3$ use $(1,1,-1)$. The multipliers are $1/\sqrt3,(1-i\sqrt3)/\sqrt3,(1+i\sqrt3)/\sqrt3$. With $1+e=2/\sqrt3$ the nonreal correction vanishes, and replacing DC by one gives the orthogonal column $(2/3,2/3,-1/3)$. Here $e$ bounds only the *upward* deviation, and is smaller than $\epsilon$. The example illustrates the formula without invoking the two-sided estimates for that choice of scale.

## A charged construction for arbitrary lengths

The model has square roots but no primitive for an arbitrary root of unity. We use a rational approximation to choose the signs, then an exactly orthogonal rational map for the output. Orthogonality itself is never inferred from a tolerance.

**Convolution and chirps.** Real polynomial multiplication to degree $O(d)$ costs $O(d\log(2d))$ by padding to a power of two. Its roots are obtained by the half-angle identities starting from $i$. Folding the product modulo $X^d-1$ gives cyclic convolution and tests the Gram identity exactly. For a DFT at general $d$, write
$$
 e^{2\pi i jk/d}=e^{\pi i j^2/d}e^{\pi i k^2/d}e^{-\pi i(j-k)^2/d}.
$$
Use conjugates for the other sign. This is a diagonal, one ordinary convolution, then a diagonal. Set $\tau=(10d)^{-16}$. For every required chirp approximate its rational number of turns by a dyadic number to within $\tau^3/100$, evaluate by half-angle and binary powering, and round both components to a common dyadic grid of spacing at most $\tau^3/100$. Each complex error is below $\tau^3$. All angle and grid searches use $O(\log(2d))$ comparisons and arithmetic per value. The resulting linear map has entry errors at most $4\tau^3$ by telescoping the three factors. Its entries have a known common denominator of $O(\log(2d))$ bits, since each is a product of three dyadic chirps, even though the convolution circuit uses exact radicals inside.

**The sign decision.** Approximate $\lambda_k$ using those chirps and the exact factor $1/\sqrt d$, with error below $\tau^2$. Use conjugate mates explicitly and compute the real modes exactly. Set $e$ to the largest measured absolute radial deviation plus $2\tau^2$. The Gram gap gives $\epsilon\le e\le2\epsilon$ in the nonexact case. For this same $e$, compute $v_k,r_k,h_k$ with the measured multipliers. All measured radii are between $1/3$ and $1+e$. The unit phases change by at most $6\tau^2$, and $\sqrt{1-r_k^2}$ by at most $2\tau$ using the square-root Hölder inequality. As $e\ge1/(3d)$, this changes $h_k$ by at most $4\sqrt d\,\tau$.

Implement $A$ by the chirp circuit with input factors $i v_k h_k/\sqrt d$, rounding these measured factors componentwise to the same grid. Take real parts. Each resulting entry differs from the ideal by at most $20\tau$. Its denominator divides the fourth power of the grid denominator. Divide this rational map by two, pad zero columns and apply [the balancing theorem](balance.md) with $p=1$. Indeed $20d\tau$ bounds the operator error before division, and the scaled entry bound is at most $1/\sqrt d$. Undoing the factor two in the bound and charging $20d\tau$ per row transfers the constant discrepancy to the ideal $A$. This proves (2) with an absolute constant and produces the required signs.

### Exact orthogonal output

Form the unit multipliers using those signs and the measured radii and phases. Each is within $4\tau$ of the corresponding ideal $u_k$. For each nonreal pair, choose a unit square root $w$ of its measured multiplier with $\operatorname{Re} w\ge0$. At $-1$ choose $i$ on the representative. Use the conjugate on the mate. Real square roots and signs suffice to calculate the half angles. Set
$$
 t_k=\frac{\operatorname{Im} w}{1+\operatorname{Re} w},\qquad
 |t_k|\le1,\qquad
 w=\frac{1+i t_k}{1-i t_k}.
$$
Use $t_k=0$ on the real modes. The inverse DFT of $i t_k$ is real and skew under $j\mapsto-j$. Compute it by the rational chirps, take real parts, round to the same grid, then antisymmetrize by taking half the difference with its reversal. The error per coefficient is at most $6\tau^3$, including the inverse transform's factor $1/d$. Thus the resulting real skew-symmetric circulant $T$ has eigenvalues within $6d\tau^3$ of the desired imaginary numbers.

Let $R$ act by the required signs on the real modes and by one elsewhere. Its first column is $e_0$ minus twice the projections of $e_0$ on the negative real modes, available using the constant and, for even $d$, alternating vectors. Return the first column of
$$
 Q=R\big((I+T)(I-T)^{-1}\big)^2 .
$$
This is exactly orthogonal because $T^\top=-T$ and the factors commute. On the imaginary axis the squared Cayley map has Lipschitz constant four, by differencing the two fractions and using unit modulus. Hence $\|Q-Q_*\|_{2\to2}\le4\tau+24d\tau^3$. Even after multiplying by $\sqrt d$ this is $O(\sqrt\epsilon)$ by the Gram gap. This proves (1).

For the inverse compute a Bézout cofactor of the polynomial of $I-T$ modulo $X^d-1$ by [fast extended Euclid, Theorem 4.3](https://perso.ens-lyon.fr/bruno.salvy/data/poly-CA.pdf#page=64). There is no common root since all eigenvalues of $T$ are imaginary. Normalize the constant gcd to one. The same calculation works directly on the sign polynomial for an invertible $C$ if a dual transform is wanted. This costs $O(d\log^2(2d))$ field operations with padded multiplication. Subsequent products and applications are ordinary convolutions. No short bit bound on the output fractions is needed here.

## A small change that breaks polar normalization

Take a sequence of the odd, centered words in the premise and let $U$ be the ordinary polar circulant with eigenvalues $\lambda_k/|\lambda_k|$. Write $q$ for its first column and $b$ for the first column of $U^2$. Then
$$
 \|q-a/\sqrt d\|_2\le\epsilon,\qquad \|b\|_2=1,\qquad
 |b_0|\le 2\epsilon+1/d.
$$
For the last inequality compare $\sum_j q_j q_{-j}$ with $d^{-1}\sum_j(-1)^j$. Pick a nonzero $j$ minimizing $|\sqrt d\,q_j-a_j|^2+|b_{2j}|^2$. Its value is at most $(d\epsilon^2+1)/(d-1)$ because doubling permutes the indices. Flip both $a_j$ and $a_{-j}$. This preserves the skew relation. The normalized continuous modulus changes by at most $4/\sqrt d$, preserving the asymptotic premise with a possibly smaller positive rate constant.

To check the new polar column $q'$, let $E=C'-C$. At each multiplier $\lambda$ with unit phase $v$, the derivative of $z\mapsto z/|z|$ in direction $h$ is $(h-v^2\bar h)/(2|\lambda|)$. The second derivatives are uniformly bounded on a fixed annulus around the unit circle. Since $\|E\|_{2\to2}\le4/\sqrt d$, the new polar matrix is
$$
 U'=U+(E-U^2 E^\top)/2+
 O_{2\to2}(\epsilon/\sqrt d+1/d).
$$
Here conjugating the multiplier corresponds to transposition. Taking entry $(j,0)$ gives
$$
 \sqrt d\,q'_j=\sqrt d\,q_j-a_j+a_j b_{2j}+a_{-j} b_0+
 O(\epsilon+d^{-1/2})=o(1).
$$
Thus the perturbed word still has uniformly flat Fourier modulus but its polar factor has a vanishing relative entry. This is a two-sign perturbation to retain skew symmetry. With no skew requirement a single flip at $j$ suffices, omitting the $b_0$ term. The example defeats automatic two-sided entry control by polar normalization. It does not by itself disprove an upper peak bound.
