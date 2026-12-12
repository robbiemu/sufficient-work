# Value-norm sampling with a four-head FP32 certificate

At fixed dimension 128, a paid softmax sampler tilted by a two-byte upper value norm suffices for a 5% original-RMS certificate with **4,608 accepted rows per head**. The issuer uses an ordinary average of bounded importance-weighted vectors. A second issuer uses **8,192 direct integer-ticket draws** from a quantized score distribution and needs no score evaluation after its address tables are ready. Each bound applies simultaneously to four heads with failure probability below 0.05. The two issuers differ in their row laws and preprocessing constants. [Direct integer-ticket issuer](direct.md) · [Native comparisons](screen.md)

Condition on a nonempty append-only prefix, its published checked index, all current queries, and previous calls before using this call's fresh randomness. In each head let the exact integer dots be \(A_i\), their maximum \(m\), \(C=2^{266}\sqrt{128}\), \(w_i=\exp((A_i-m)/C)\), \(D=\sum_iw_i\), and \(p_i=w_i/D\). Each original value \(v_i\) is a finite 128-dimensional BF16 word vector. Set \(r_i=\|v_i\|\), \(o=E_pv\), \(M^2=E_pr^2\), and \(a=2^{-133}\). The keys and queries may use growing widths on the original lattice. Norms are Euclidean. A call returns ordinary round-to-nearest-even binary32 coordinates with gradual underflow. At \(M=0\) the result is zero.

## Writer and cumulative weights

Write \(k=129/128\). For nonzero \(r_i\), let \(S_i\) be the smallest binary floating value with seven fraction bits at least \(r_i\), with extended exponent range sufficient for all 128-coordinate native vectors. Set \(S_i=0\) for a zero vector. Then \(r_i\le S_i\le k r_i\), and positive \(S_i\) lie in \([a,2^{132}]\). The upper endpoint follows from \(r_i<\sqrt{128}\,2^{128}<2^{132}\) and the fact that \(2^{132}\) is available. Compute the ceiling from the exact integer \(\sum_j(v_{ij}/a)^2\) by integer square root and one final squared comparison, including a significand carry. The normalized significand is \(u_i\in\{128,\dots,255\}\). With \(S_i=u_i2^{e_i-7}\), the unbiased exponent \(-133\le e_i\le132\) takes nine bits and the fraction takes seven. An unused code represents zero.

The integer ticket weight \(s_i=2^{140}S_i=u_i2^{e_i+133}\) lies in \([0,2^{272}]\). Store the two-byte codes in the existing blockwise partition permutation. Store cumulative integer weights at 64-slot boundaries, including the endpoints, and the extrema of the positive codes. Prefix queries buy a boundary total and at most 63 local codes. They give a span's weight, test whether a halfspace contains a positive value, and locate a weighted slot by binary search for the first prefix strictly above its ticket. Zero weights and duplicate keys cause no ambiguity. The prefix bit width is at most \(273+\lceil\log_2(n+1)\rceil\). Rebuilding the codes and sums in a carry block has linear work up to the charged bit widths. The fixed word sizes in this paragraph depend on *native BF16 values*. A value format with growing exponent range must pay for its corresponding summary widths.

## Exact tilted row law

Let \(Z=\sum_i w_i S_i\), \(R=Z/D\), and \(q_i=w_i S_i/Z\) for \(Z>0\). A positive total in the writer's prefix detects this last condition because every exact softmax weight is positive. Binary search integer halfspaces for \(m\) and for the maximum \(m_+\) among rows with \(S_i>0\). For the latter, test the positive span sum. Even when the top-scoring original rows all have zero values, both searches have a charged \(O(b+1)\) passes for coordinate bit width \(b\).

On positive rows put \(u'_i=\exp((A_i-m_+)/C)\), \(Z_+=\sum u'_i S_i\), and let \(s_*\) and \(s^*\) be the minimum and maximum positive \(S_i\). Use the categorical score-cap construction based at \(m_+\) with
\[
 J=\lceil\log_2(n+1)\rceil+\lceil\log_2(s^*/s_*)\rceil .
\]
Its dyadic caps on positive rows obey \(u'_i\le c_i\le3u'_i+2^{-J}\). Rows with zero value can occur above \(m_+\) and receive zero tickets throughout. On the positive support \(Z_+\ge s_*\), so
\[
 Z_+\le B_S=\sum c_iS_i\le3Z_++n2^{-J}s^*<4Z_+.
\]
The paid score spans give exact integer span tickets \((2^J c)\sum_{i\text{ in span}}s_i\). Select a uniform ticket in their total by rejection of out-of-range fair-bit words. In its span divide the local ticket by \(2^Jc\) and use weighted prefix selection. Buy the proposed key and accept with probability \(u'_i/c_i\) by the directed fair-bit comparison of the established categorical construction. Conditional on acceptance the row law is exactly \(q_i\). Fresh attempts give independent successes, with fewer than four expected proposals per success. Only accepted rows need their original values. No lower bound on the smallest positive score weight is used. [Cap construction and directed acceptance](../categorical/proof.md)

## Scalar normalization with finite precision

The issuer needs a multiplier for \(R\). Its magnitude can be far below every ordinary floating-point number because the two maxima may differ. Set \(g=(m-m_+)/C\) and \(H_0=\lceil\log_2(n+1)\rceil+277\). Test \(g\ge H_0\) exactly by squaring nonnegative integers, using \(C^2=128\,2^{532}\). In that branch \(R\le n2^{132}e^{-g}<a/4096\) since \(D\ge1\). Return zero. For any positive \(R\), the inequalities
\[
 \|o\|\le E_p r\le R\le kM,\qquad M^2\ge aE_p r\ge aR/k
\]
give \(\|o\|/M\le\sqrt{kR/a}\). This proves the guarantee in the large-gap branch.

Otherwise \(0\le g<H_0\), and \(R=e^{-g}Z_+/D\). The following deterministic procedure encloses both positive scalar sums. For a nonnegative scalar channel \(t_i\), take its positive support, its own maximum dot \(m_t\), its positive extrema \(t_*,t^*\) and
\[
 W=\sum_{t_i>0} t_i e^{-(m_t-A_i)/C},\qquad
 H=\lceil\log_2(n+1)\rceil+\lceil\log_2(t^*/t_*)\rceil+20.
\]
Use \(t_i=1\) for \(D\) and \(t_i=S_i\) for \(Z_+\). Write \(z=(m_t-A_i)/C\). Keep \(0\le z\le H\), splitting into intervals of width \(h=2^{-16}\), assigning a boundary to the interval ending there, and including \(z=0\) in the first. A prefix cut \(z\le jh\) is exactly \(A_i\ge m_t-\lfloor Cjh\rfloor\), computable by integer square root. In the positive-value channel, rows with \(z<0\) have zero weight and therefore do not affect the sums. Obtain band totals by differencing paid scalar halfspace sums. The omitted scalar total is at most \(nt^*2^{-H}\le2^{-20}W\), using \(W\ge t_*\).

For each interval ending at \(x\), multiply its integer or dyadic scalar sum by a dyadic lower bound on \(e^{-x}\) with relative deficit at most \(2^{-20}\). Since \(x\le H\) and \(e^{-H}>2^{-2H}\), absolute precision \(2^{-2H-22}\) suffices, including fixed outward-rounding guard bits. The directed exponential routine in the categorical construction supplies these bounds in polynomial bit work. Use a common binary denominator for all coefficients and add the finite products exactly. The resulting \(W_L\) satisfies
\[
 (1-d)W\le W_L\le W,\qquad d=2^{-15},
\]
because \((1-2^{-20})^2e^{-h}\ge1-2\cdot2^{-20}-h>1-d\). Enclose \(e^{-g}\) to the same one-sided relative tolerance \(d\), using \(g<H_0\), an outward enclosure of \(g\), and absolute precision polynomial in \(H_0+b\). Put \(\widehat R=(e^{-g})_L (Z_+)_L/D_L\), an explicitly known rational. Then
\[
 (1-d)^2\le\widehat R/R\le (1-d)^{-1},\qquad |\widehat R/R-1|\le\delta=2^{-14}.
\]
This construction does not price a tiny full-origin numerator as a free accurate real. It can perform millions of halfspace passes on short prefixes. For the two scalar sums the literal count is \(65,536\,[2\lceil\log_2(n+1)\rceil+\lceil\log_2(s^*/s_*)\rceil+40]\) excluding the maximum searches. The output-only issuer uses much coarser cells.

## Concentration and the emitted words

For an exact tilted draw \(I\), define the proof variable \(Y=R v_I/S_I\). Then \(E_qY=o\), \(\|Y\|\le R\le kM\), and
\[
 E_q\|Y\|^2=R E_p[r_i^2/S_i]\le R E_p r_i\le k M^2,
\]
where zero-row summands are zero. Thus the centered norm is at most \((k+1)M\) and the centered second moment at most \(kM^2\).

For independent centered Hilbert-space increments bounded by \(B\) with total second moment at most \(V\), corrected Pinelis Theorem 3.3 implies
\[
 \Pr(\|\textstyle\sum X_j\|\ge x)\le 2\exp\left[-\frac{x^2}{2(V+Bx/3)}\right].
\]
Hilbert spaces have smoothness constant one. The theorem's moment condition holds with \(\Gamma=B/3\), since \(\sum E\|X_j\|^m\le B^{m-2}V\) and \(m!/2\ge3^{m-2}\) for \(m\ge2\). Pad the finite sequence by zero increments. The corrected denominator is \(V+\Gamma x+\sqrt{V(V+2\Gamma x)}\le2(V+\Gamma x)\). The four-head union bound contributes the factor eight below. The 1994 printing and 2012 arXiv version omit the first \(\Gamma x\) term. [Pinelis, Theorem 3.3](https://arxiv.org/pdf/1208.2200) · [Pinelis, 1999 correction](https://doi.org/10.1214/aop/1022874833) · [One-page correction, PDF](https://scispace.com/pdf/correction-optimum-bounds-for-the-distributions-of-37tyls4hlm.pdf)

Take \(L=4608\) and \(t=0.048\). If \(\widehat R\le a/441\), return zero. Then \(\|o\|/M\le\sqrt{k/[441(1-\delta)]}<0.04781\). Otherwise \(M>a/[21\sqrt{k(1+\delta)}]\). Compute the exact rational mean of \(v_I/S_I\), scale it by \(\widehat R\), project each coordinate onto the closed BF16 finite-magnitude interval, and round to nearest-even binary32. Each component of \(v_i/S_i\) has denominator dividing the fixed integer \(2^{258}\operatorname{lcm}(128,\ldots,255)\), since \(v_{ij}/a\) is integral and \(e_i\le132\). One integer accumulator per coordinate therefore suffices at \(O(1+\log L)\) bit width for the original fixed value format. Rational clipping and rounding can use integer comparisons with dyadic breakpoints, including ties. Clipping decreases distance to the exact \(o\) and does not increase the norm.

The difference from the ideal sample mean before clipping is at most \(\delta kM\). For a finite clipped vector \(y\), ordinary binary32 rounding gives \(\|\mathrm{RN}(y)-y\|\le2^{-24}\|y\|+\sqrt{128}\,2^{-150}\), using the normal relative spacing and the subnormal absolute spacing. Its input has norm at most \((1+\delta)kM\). On \(\|\bar Y-o\|\le tM\) the emitted error divided by \(M\) is consequently at most
\[
 t+\delta k+2^{-24}(1+\delta)k+21\sqrt{128k(1+\delta)}\,2^{-17}<0.049882.
\]
The four-head failure probability is at most
\[
 8\exp\left[-\frac{4608(0.048)^2}{2(k+(k+1)0.048/3)}\right]<0.048553.
\]
No independence between heads is needed for this last step. Conditional-on-prefix iid draws within each active head suffice.

At fixed rational \(127/128<\beta<1\) and fixed native value format, the reviewed partition yields expected bit work and expected aligned 128-byte backing accesses of \((n^\beta+L_{\rm total})\operatorname{poly}(b+\log(n+1)+\log(L_{\rm total}+1))\) each. This includes preparation, finite normalizer work, fair bits, proposed keys, accepted values and original output words. The index has \(O(n(b_K+\log(n+1)))\) additional bits and expected \(n\operatorname{poly}(b_K+\log(n+1))\) construction for each fixed history. The established large constants in geometry apply to every score cut. [Partition statement and signed-sum comparison](../partition/proof.md)

## Examples and scope

For equal scores on \(v_1=e_1\), \(v_2=-3e_1\), and \(v_3=0\), ordinary softmax gives probability \(1/3\) to each. Here \(R=4/3\), so tilted draws produce \(+4e_1/3\) and \(-4e_1/3\) with probabilities \(1/4,3/4\). Both laws estimate \(-2e_1/3\). Their centered second moments are \(26/9\) for ordinary and \(4/3\) for tilted. The true tilt can *increase* the number of distinct values touched at a fixed budget by flattening a highly concentrated ordinary law. Zero vectors remain in \(D\) even though they own no tilted tickets.

A zero-valued score maximizer and one nonzero vector \(ae_1\) far below it separate the two maxima. Its true \(R=a e^{-g}/(1+e^{-g})\) can have exponentially many leading zero bits in the input bit width. The exact tilted sampler returns the second row with probability one. The large-gap output guard already certifies zero within the original RMS tolerance.

Norm-product sampling is classical. For a one-row softmax matrix multiplied by the value matrix, Drineas, Kannan and Mahoney's optimal column-row probabilities are proportional to \(p_i\|v_i\|\). Existing value-aware attention and importance-sampling work also predate this construction. The contribution studied here is paid finite-precision realization, an explicit actual-FP32 constant under the original RMS criterion, and comparisons with scalar-energy and signed-sum indices. [Drineas, Kannan and Mahoney, Section 4](https://www.cs.purdue.edu/homes/pdrineas/documents/publications/Drineas_SICOMP_06a.pdf) · [Value-aware Approximate Attention](https://aclanthology.org/2021.emnlp-main.753/) · [Zeng et al., importance sampling in attention](https://proceedings.mlr.press/v139/zeng21a.html)
