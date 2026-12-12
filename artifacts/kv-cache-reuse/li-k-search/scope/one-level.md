# A fixed-threshold certificate for an exact Li sample

Consider a nonempty cache of \(n\) rows in dimension 128, with \(H\ge1\) fixed query heads sharing the cache. Keys and queries have coordinates in \(2^{-133}\mathbb Z\), with maximum integer magnitude bit length \(b\). Values are finite native BF16 vectors. For each head use the original scaled dot scores, \(c^*=\max_i s_i\) over the entire cache, \(w_i=\exp(s_i-c^*)\), \(D=\sum_i w_i\), \(N=\sum_i w_iv_i\), \(o=N/D\) and \(M^2=\sum_i w_i\|v_i\|_2^2/D\). In particular \(1\le D\le n\). The last 64 positions and the incomplete 128-token block form the exact window \(R\) with at most 191 rows. The other rows form \(P\). A sufficiently short prefix can consist entirely of the window. The call's input is fixed before its fresh bits. [Li, Sections 3 and 4.1](https://arxiv.org/html/2610.24991v1#S3)

**Claim.** Suppose a paid primitive returns exactly Li's joint sample at the pre-mark thresholds below. Across rows the uniform marks are independent, and each row shares its mark across heads. The issuer below returns an actual FP32 vector \(x_h\) for every head, with

\[
 \Pr\{\exists h:\|x_h-o_h\|_2>M_h/20\}<1/20.
\]

The expected number of sampled pool rows is at most \(H2^{18}\) **per head**, independent of \(n\), scores and value distribution. On every tape the issuer adds only \(O_H((1+|\bigcup_h S_h|)\operatorname{poly}(b+\log(n+1)))\) work after the paid sample and the deterministic normalizer bound. Thus a fixed-dimensional primitive with expected query work \(O_H((n^\alpha+1+\sum_h\mathbb E|S_h|)\operatorname{poly}(b+\log(n+1)))\), \(\alpha<1\), gives expected \(o(n)\) total query work for \(b=\operatorname{polylog}(n+1)\), using the existing paid normalizer index. Take the larger of the candidate and normalizer exponents. This is a fixed-threshold guarantee for an HT estimate. Li's empirical stopping rule is a separate algorithm. [Li, Section 4.3](https://arxiv.org/html/2610.24991v1#S4.SS3)

## Choice before the random draw

The checked integer halfspace construction gives a deterministic dyadic lower mass \(B=\sum_i\widetilde w_i\), with \(0\le\widetilde w_i\le w_i\) and \(w_i-\widetilde w_i\le w_i/64+2u\), where \(2nu\le 2^{-23}D\). It obtains the exact integer maximum and pays for all bin counts. Set

\[
 U=\frac B{1-1/64-2^{-23}}.
\]

Summing the pointwise bound gives \(D\le U\le D/(1-1/64-2^{-23})<(33/32)D\). Computing \(U\) uses rational arithmetic on the purchased counts and coefficients. This inequality holds on every input of the fixed-dimensional index. [Growing-precision mass bins and construction accounting](../../rolling-pilots/length-scaled-regions/paid-query/precision.md)

Set \(k=H\,2^{18}\). Independently of the new marks, each head chooses the least integer \(\ell\) with \(2^\ell\ge U/k\) and sets \(\tau=2^\ell\). Compare a numerator and a shifted denominator to choose \(\ell\). Negative \(\ell\) are allowed. Then

\[
 \frac{D}{k}\le \frac{U}{k}\le\tau<\frac{2U}{k}
 <\frac{33}{16}\frac Dk,\qquad
 \mathbb E|S|=\sum_{i\in P}\min(1,w_i/\tau)\le D/\tau\le k.
\]

Each \(i\in P\) belongs to \(S\) when its fresh common uniform is at most \(\min(1,w_i/\tau)\). Define the ideal HT denominator and numerator by taking \(w_i\) on the window, \(\max(w_i,\tau)\) on each hit and zero on each omitted pool row. [Li, Sections 4.1 and 4.2](https://arxiv.org/html/2610.24991v1#S4.SS1)

## The probability certificate

Drop the head subscript. Write the ideal sums as \(\widehat D,\widehat N\). Take expectations conditional on the entire input and the published structure. On light rows, \(X_i\) has mean \(w_i/\tau\). The window and heavy rows are deterministic. Thus, with \(Z=\widehat N-o\widehat D\),

\[
\mathbb E\widehat D=D,\quad
\operatorname{Var}\widehat D=\sum_{\rm light}w_i(\tau-w_i)\le\tau D,
\quad
\mathbb E\|Z\|_2^2
=\sum_{\rm light}w_i(\tau-w_i)\|v_i-o\|_2^2
\le\tau D M^2.
\]

The centered sum has mean zero. Independence across rows eliminates its cross terms, and \(\sum_i w_i\|v_i-o\|_2^2=D(M^2-\|o\|_2^2)\). These are Li's Theorem 1 moments evaluated at the true, deterministic \(o\). The algorithm need not know \(o\) or \(M\). [Li, Section 5 and Appendix A.2](https://arxiv.org/html/2610.24991v1#A1.SS2)

For \(M>0\), Chebyshev's inequality for \(\widehat D\) and Markov's inequality for \(\|Z\|_2^2\) give

\[
 \Pr\{\widehat D<3D/4\text{ or }\|Z\|_2>DM/64\}
 \le (16+4096)\tau/D.
\]

The probability of this event for at least one positive-\(M\) head is below \(4112(33/16)/2^{18}=8481/262144<1/20\). A union bound suffices for the shared head marks. If \(M=0\), positive original weights force every value to be zero. Every tape returns the zero vector in that case.

## Issuing finite words

For each acquired row of \(R\cup S\), compute a lower dyadic \(a_i\) with \(0\le a_i\le w_i\) and \(w_i-a_i\le2^{1-p}\), taking \(p=\operatorname{bitlength}(n)+21\). An outward weight interval of width \(2^{-p}\) suffices after rounding its nonnegative lower endpoint down to units of \(2^{-p}\). A row with scaled deficit \(c^*-s_i\ge p\) can use zero because \(e^{-p}\le2^{-p}\). This test compares nonnegative integer squares for the fixed \(\sqrt{128}\) scale. Remaining arguments have magnitude \(O(p)\). A directed square-root enclosure and exponential series at \(p+O(\log(p+1))\) precision, with guard bits or exact rational series bounds, cost polynomial in \(b+p\). For example, divide the exponent by a power of two until its magnitude is at most one, enclose the alternating exponential series to the desired accuracy there, then square back. Intermediate values in \([0,1]\) amplify absolute error by at most 2 per squaring. Directed intervals can handle equality at a rounding boundary without deciding an exact transcendental floor. [Directed arithmetic details in the existing weight construction](../../rolling-pilots/length-scaled-regions/paid-query/precision.md)

Use \(a_i\) for each window row and \(\max(a_i,\tau)\) for each sampled pool row. Let \(\widetilde D,\widetilde N\) be their exact dyadic sums and weighted value sums. If \(\widetilde D=0\), return the FP32 zero vector immediately. Otherwise round each coordinate of the rational \(\widetilde N/\widetilde D\) exactly to nearest FP32 with ties to even. It is a convex combination of finite BF16 values. Neither branch needs an additional scan.

On each acquired row, let \(e_i\) be its loss of ideal HT coefficient. Monotonicity and the 1-Lipschitz property of \(t\mapsto\max(t,\tau)\) imply \(0\le e_i\le w_i-a_i\le\min(w_i,2^{1-p})\). Set \(e_i=0\) elsewhere. This proof uses neither a numerical heavy/light classification nor a separation bound for \(w_i=\tau\). For \(\eta=2^{-10}\),

\[
 \sum_i e_i\le n2^{1-p}<\eta^2 D,\qquad
 \sum_i e_i^2/w_i\le \sum_i e_i\le\eta^2 D.
\]

The denominator loss is at most \(\eta^2D\), and Cauchy–Schwarz bounds the numerator error by \(\sqrt{\sum_i e_i^2/w_i}\sqrt{\sum_i w_i\|v_i\|_2^2}\le\eta D M\). On the good event from the preceding section, \(\widetilde D\ge(3/4-\eta^2)D>0\) and

\[
 \left\|\frac{\widetilde N}{\widetilde D}-o\right\|_2
 \le \frac{1/64+\eta+\eta^2}{3/4-\eta^2}M.
\]

The retained BF16-value rounding lemma gives \(\|\mathrm{RN}_{32}(o)-o\|_2\le 2^{-17/2}M\), including subnormals. For \(y=\widetilde N/\widetilde D\), componentwise nearest rounding gives \(\|\mathrm{RN}_{32}(y)-y\|_2\le\|\mathrm{RN}_{32}(o)-y\|_2\). A triangle inequality finishes the bound

\[
 \|x-o\|_2
 \le \left[2\frac{1/64+2^{-10}+2^{-20}}{3/4-2^{-20}}+
             2^{-17/2}\right] M
 <0.048M<M/20.
\]

For example \(2^{-17/2}<1/350\); replacing it by \(1/350\) gives the same strict \(0.048\) inequality using rational arithmetic. [Nearest-word lemma, including the zero-RMS case](../../rolling-pilots/length-scaled-regions/paid-query/proof.md#actual-fp32-certificate)

## Scope

For \(H=4\), this proof permits \(k=1{,}048{,}576\) expected hits per head. At practical context sizes this upper bound can exceed the entire cache. The claim concerns expected query work and a per-call failure budget. Individual random tapes can produce many more hits than their expectation. The construction preserves the HT sampler and certifies its issued ratio with a bound chosen before sampling. The dense example for Li's adaptive empirical rule is [separate](stopping-boundary.md). The candidate complexity above is a premise of this composition and needs its own geometric and bit-cost proof.
