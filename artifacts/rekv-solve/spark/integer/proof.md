# An integer reader with a bounded BF16 return

This is an arithmetic proof for the algorithm in integer_oracle.py and
for device implementations satisfying the contracts below. It covers a
successful pressure check. A failed or unsupported head requires another
read or a separately certified fallback. There is no assertion of
unconditional termination, performance, or compiler correctness.

## Inputs and contracts

The inputs are the represented BF16 operands, a 128-dimensional query
and at most 65,536 pairs. The target is dense softmax attention at
temperature factor \(s=1/\sqrt{128}\) using exact real arithmetic.
Require every input to be finite, a multiple of \(2^{-55}\), and at most
\(2^{16}\) in absolute value. The affine offsets and slopes are BF16,
on the \(2^{-34}\) grid with the same magnitude cap. A slope times the
maximum code magnitude is at most \(2^{17}\). All geometry fields are
certified upper bounds, at most \(2^{26}\). All operator fields are
clamped above by eight times their row field, which is valid on 32 rows.

Write \(U\) for an upper bound on all real and affine value row norms,
and \(V_*\) for a lower bound on the largest real value row norm.
Except for all-zero values, require \(2^{-34}\le V_*\le U\le2^{22}\).
Also check \(\|\mu_V\|_2+2^{b_V-1}\|\sigma_V\|_2\le128U\) on each sealed
tile. Set \(\tau=V_*/20\). Round the coefficient's copy of \(\tau\)
**up**, and the pass threshold \(1/20\) **down**. When \(U=0\) the
numerators and the correct answer are zero.

The device contract uses signed byte products with signed 32-bit sums,
ordinary IEEE binary32 RN, FMA, RN square root and division, and an RN
BF16 return. Each nonnegative reduction or signed weighted reduction may
use any ordinary summation order. The scalar score and affine offset
reductions over 128 channels have depth at most seven. Preserve the
specified products and FMA and disable reassociation and fast math. Use
identical pivots and exponent functions for the statistic and output
reductions of a head. The query codes can in fact be any in-range
integers if their residuals are measured as specified. No floating-point
MMA is used.

[PTX integer MMA](https://docs.nvidia.com/cuda/parallel-thread-execution/index.html#warp-level-matrix-instructions-mma)
defines integer accumulation in s32. The
[non-flushing PTX base-2 exponential](https://docs.nvidia.com/cuda/parallel-thread-execution/index.html#floating-point-instructions-ex2)
has a maximum error of 2 ulp from correctly rounded. A device port may
instead supply any range-clipped exponential satisfying the
inequality below. The CPU replay checks that inequality against directed
intervals at every exponent used to certify an output.

Write \(u=2^{-24}\), \(\eta=2^{-149}\), and
\(\gamma_n=nu/(1-nu)\). A rounded operation obeys
\(|\operatorname{RN}(x)-x|\le u|x|+\eta\). In an ordinary sum of
products with \(n\) leaves each exact product can be perturbed by at
most \(\gamma_{n+1}\) relative, with additive underflow bounded by
\(4n\eta\) per coordinate, for \(n\le512\). This follows by expanding
the tree and charging each rounding to the leaves below it. The norm
version charges \(\gamma_{n+1}\) times the sum of the input vector
norms by the triangle inequality, even with different orders on
different channels. The additive bound gains a factor \(\sqrt{128}\).

## Reconstructing the integer products

A sealed tile has 128 rows. Its mathematical proxies are
\(K'=\mu_K+\sigma_K C_K,\ V'=\mu_V+\sigma_V C_V\) channel by channel.
Key codes have \(b_K=8,9,10\) signed bits and values \(16-b_K\)
signed bits. With \(a=2^{b_K-8}\), the two bytes store
\(\lfloor C_K/a\rfloor\) and \(a C_V+(C_K\bmod a)\). Recover \(C_V\)
by signed floor division. The intercept and slope headers and the
codes completely specify the proxies. Their binary64 reconstruction
is exact on the stipulated grid.

For a head put \(p=q\sigma_K\) and choose a positive binary32 \(t\)
and integers \(I\in[-W,W]\) approximating \(p/t\), where \(W=32512\).
The implementation sets \(t=\max(2^{-80},\operatorname{RN}(\max|p|
\operatorname{RN}(1/W)))\). Both \(I\) and weight codes use
\(H=\lfloor (I+128)/256\rfloor,\ L=I-256H\). Thus \(|H|\le127\),
\(-128\le L\le127\). The high and low planes of six heads fit in
twelve rows of one sixteen-row MMA operand.

Each single-plane 128-term dot has sum of absolute products at most
\(128^3\). After restoring the key digits, the largest scaled high
query component in the dot is bounded by
\(128\cdot512\cdot127\cdot256=2,130,706,432\). Even adding
\(128\cdot512\cdot128\) stays strictly below \(2^{31}\).
Restoring the query digits first is safe too, since then the largest
scaled term is bounded by \(128\cdot W\cdot512\) and the extra low
key term by \(128\cdot W\cdot3\). Value codes have magnitude at most
128. Every intermediate sum, including reassembly, fits s32.
The integer mass is at most \(128W<2^{22}\), hence exactly convertible
to binary32. On CPU the plane dots are ordinary binary64 products and
sums of integers with partial magnitudes below \(2^{22}\).

## Score errors

For a page write \(M(X)\) for a bound on the largest row norm and
\(S(X)\) for an operator norm bound. Let \(H_K\) bound both \(M(K')\)
and \(\|\mu_K\|\). The products \(p=q\sigma_K\) and \(q\mu_K\)
are exact in binary32 by the BF16 significand and grid restrictions.
The device measures \(r=\operatorname{FMA}(-t,I,p)\).
It computes \(Q,R\) from \(q,r\), respectively, as
\((1+2^{-14})\operatorname{RN}(s)\sqrt{\sum x_i^2+2^{-110}}\)
in ordinary binary32. These quantities exceed
\((1+2^{-20})s\|q\|\) and \((1+2^{-20})s\|p-tI\|\).
Indeed the sum error is bounded by \(\gamma_{129}\) and
\(512\eta\), absorbed by the pad. The additional relative
roundings of the residual, square root, products and scale take fewer
than eight factors \(1\pm u\). The exact residual is on the
\(2^{-103}\) grid, so a nonzero one rounds normally.

The logit is the binary32 product of the rounded scale and
\(\operatorname{FMA}(t,\operatorname{RN}(I^\mathsf{T}C_{K,i}),
\operatorname{tree}(q\mu_K))\).
Define \(T=\|q\|H_K\), \(e_i=(p-tI)^\mathsf{T} C_{K,i}\).
The tree error is at most \(\gamma_7T\). Integer-to-float conversion
contributes at most \(u(2T+|e_i|)\), since
\(|p^\mathsf{T}C_{K,i}|\le2T\).
Before these two errors the FMA result has magnitude at most
\(T+|e_i|\). FMA rounding, scale rounding and final multiplication
cost at most \(\gamma_3\) times this size plus the preceding errors.
Consequently the total error from the affine score is at most
\[
 s\left[16uT+(1+16u)|e_i|\right].
\]
All these operations have normal nonzero results by the grid bounds
and the scale floor. On a raw tile the products \(q K_i\) are exact
and the depth-seven tree and scaling cost at most \(\gamma_9s\|q\|M(K)\).
Set \(H_K=M(K)\) and all operand and code residual fields to zero there.

With \(\rho=2^{-20}QH_K\), compute
\[
 d=(1+2^{-14})(Q M(K-K')+R M(C_K)+\rho+2^{-80}),\qquad
 D=(1+2^{-14})(Q S(K-K')+R S(C_K)+\sqrt{32}\rho+2^{-80}).
\]
The extra factor covers the at most eight nonnegative operation
roundings per term and the rounded square root constant. The pad
covers underflows. These are bounds on the infinity and Euclidean
norms of the dense-minus-emitted logit vector by the row and operator
inequalities. Reject every head with any \(d>1\), even when the
corresponding tile appears to contribute zero. When \(d\le1\), the
operator clamp ensures \(D<16\).

## Exponential and local weights

For represented scores \(x\le m\), put \(\lambda=\exp(x-m)\).
The emitted factor \(h\) is the exponential instruction on
\(\operatorname{RN}(\operatorname{RN}(x-m)\operatorname{RN}(\log_2 e))\),
clipped to \([0,1]\). Then
\[
 |\lambda-h|\le 2^{-15}h+2^{-110}.
\]
On \([-80,0]\) the natural exponent perturbation is at most
\(80\gamma_3+2^{-140}<1.44\,10^{-5}\). The exponential changes by
a factor between \(\exp(-1.44\,10^{-5})\) and
\(\exp(1.44\,10^{-5})\). It stays normal, so correct rounding and
the two-ulp instruction error cost less than \(16u\) relative, even
across a binade boundary. Their product fits the stated allowance
in either direction. Clipping cannot increase the distance. Below
\(-80\), the rounded argument is no larger than its bound at \(-80\)
by monotonicity of RN. Both exponential results are below
\(2^{-111}\), including the subnormal ulp allowance. A masked row
with score minus infinity has zero weight. The represented maximum
is a valid pivot regardless of whether it is the dense maximum.

Let \(e=\operatorname{RN}(Wh)\), and \(b\) be the nearest integer
in \([0,W]\) for compressed rows, or \(e\) itself on raw rows.
Then, before guard arithmetic,
\[
 \sum|W\lambda-b|\ \le\
 (1+2^{-13})\sum|e-b|+2^{-13}\sum b+2^{-65}.
\]
Indeed the error to \(e\) costs less than \(2^{-14}e+2^{-93}\)
per row, and \(e\le b+|e-b|\). The nearest integer's measured
discrepancy can be much smaller than charging a half-unit on every
row. All tiles use the same \(W\), which cancels in the final ratio.

## Local coefficient inequalities

Let \(w=W\exp(\text{dense score}-m)\), \(m_b=\sum b\), \(r_b=\|b\|\),
\(p_b=\max b\), \(f=1+d/2+d^2/4\), \(F=df\).
The exponential series gives \(|\exp(x)-1|\le f|x|\) on \(|x|\le d\)
because the tail coefficient \(\sum_{n\ge3}1/n!\le2/9<1/4\).
Write \(E\) for \(1+F\) times the preceding discrepancy bound.
Then
\[
\begin{split}
B_0&=\min(m_b F,r_b f D),\\
A_V&=\min(m_b M(V-V'),r_b S(V-V')),\\
A_K&=\min(B_0 M(V),S(V)F r_b,S(V)f D p_b),\\
B&=B_0+E,\qquad A=A_V+A_K+M(V)E .
\end{split}
\]
Specifically \(w-b=b(\exp(\delta)-1)+\exp(\delta)(W\lambda-b)\)
where \(\delta\) is the logit error. Sum the first term in absolute
value or apply Cauchy–Schwarz to get \(B_0\). Apply the row or
operator inequalities to that term times real values to get \(A_K\).
The remaining value difference is \(b^\mathsf{T}(V-V')\).
Thus \(A,B\) bound the Euclidean numerator and absolute mass
differences to the real sums \((V')^\mathsf{T}b,\ \sum b\) on the page.

The code uses \(\sqrt{\sum b^2+2^{-119}}\), adds \(2^{-55}\) to each
coefficient, multiplies each by \(1+2^{-11}\) and sums four pages.
Here are conservative rounding counts for these nonnegative formulas.
Mass and discrepancy sums take at most 33 RN factors each.
The moment costs at most 35, including its square root, since its pad
absorbs \(128\eta\). Each monomial in \(f,F\) costs at most six.
There is at most one of mass, moment, peak or discrepancy per product,
and fewer than 24 further factors through the final tile sum.
For a minimum, a lower multiplicative bound common to its branches
holds for the minimum too. Thus 128 factors of \(1-u\) suffice.
Subtraction \(b-e\) either subtracts zero or close nonnegative
neighbors and is exact by Sterbenz's lemma. For the remaining
underflows, \(D<16,\ f,F<2,\ M(V),S(V)\le2^{26}\),
\(m_b,r_b\le2^{20}\). An early absolute product rounding therefore
has amplification below \(2^{55}\) through any final coefficient
(at most one geometry field and one weight statistic per product).
Even \(2^{12}\) such errors of size \(\eta\) are below \(2^{-82}\).
The additive and relative pads cover both losses. The stored \(A_t,B_t\)
therefore dominate the sums of the exact page coefficients. Conservative
upper limits on a valid tile are \(A_t<2^{52}, B_t<2^{26}\), using
the row alternatives and the metadata limits.

## Arithmetic of local outputs and merge

Let \(z_t^0=\sum b,\ n_t^0=(V')^\mathsf T b\), and \(z_t,n_t\)
be the actual stored mass and numerator. The local pivot row gives
\(z_t^0>2^{14}\) and always \(z_t^0<2^{22}\). On compressed tiles
the mass is exact. The numerator uses the exact integer value dot
\(J\), via \(\operatorname{FMA}(\operatorname{RN}(J),\sigma_V,
\operatorname{RN}(z_t\mu_V))\). Its error norm is at most
\(\gamma_3 z_t^0(\|\mu_V\|+2^{b_V-1}\|\sigma_V\|)\).
On a raw tile apply the signed and positive reduction bounds to the
scalar weighted sums. Both tile types satisfy
\[
 |z_t-z_t^0|\le 2^{-16} z_t^0,\qquad
 \|n_t-n_t^0\|\le2^{-15}U z_t^0 .
\]
The raw additive underflow terms fit these bounds since
\(U z_t^0>2^{-20}\). Also \(\|n_t^0\|\le U z_t^0\).
The stored norm \(l_t=(1+2^{-11})\sqrt{\sum n_t^2+2^{-110}}\)
dominates \(\|n_t\|\), by the same argument as for \(Q\),
and exceeds \(2^{-56}\). All squared-norm reductions are finite.

Rescale to the largest tile pivot. Let \(\lambda_t,\ h_t\) denote
the real and computed exponential factors for this shift.
Use exact sums \(Z_h=\sum h_t z_t^0,\ N_h=\sum h_t n_t^0\).
Let \(z\) be the guard's FP32 reduction of \(h_t z_t\), and \(z_j\)
the independently reduced denominator used for output coordinate \(j\).
Write \(n_j\) for the corresponding reduced numerator. Then
\[
 |z-Z_h|,\ |z_j-Z_h| \le 2^{-14} Z_h,\qquad
 \|n-N_h\|\le 2^{-13} U Z_h .
\]
For the denominator use \(2^{-16}+\gamma_{513}(1+2^{-16})<2^{-14}\).
For the numerator use \(2^{-15}+\gamma_{513}(1+2^{-15})<2^{-13}\).
In both cases the remaining slack absorbs the additive terms, since
\(Z_h>2^{13}\) by the global pivot row. Also \(z<2^{32}\).

Let \(\widetilde n_j=n_j z/z_j\) exactly, to allow a different
positive reduction order in different thread blocks.
Then \(|z/z_j-1|<2^{-12}\) and
\[
 \|\widetilde n-N_h\|\le
 [2^{-13}+2^{-12}(1+2^{-13})]U Z_h .
\]
The computed \(L=(1+2^{-9})\sum h_t l_t\) dominates
\(\|\widetilde n\|\), since the weighted norm sum is at least
\(2^{-57}\), and must cover only the relative \(2^{-12}\)
denominator correction and two reductions of depth at most 513.

Write \(\widehat a,\widehat b\) for the ordinary nonnegative
FP32 reductions of \(h_t A_t,h_t B_t\) and \(N,Z\) for the
real dense numerator and denominator at the global pivot, multiplied
by \(W\). The triangle inequality gives
\[
\begin{split}
\|N-N_h\|
 &\le \sum\lambda_t A_t
   +\sum|\lambda_t-h_t| U z_t^0,\\
|Z-Z_h|
 &\le \sum\lambda_t B_t+\sum|\lambda_t-h_t| z_t^0 .
\end{split}
\]
The first sums cost at most \((1+2^{-9})\widehat a+2^{-47}\)
and \((1+2^{-9})\widehat b+2^{-73}\). For example,
\(\sum\lambda_t A_t\le(1+2^{-15})\sum h_t A_t+
512\cdot2^{52-110}\), with a nonnegative reduction loss bounded
by \(\gamma_{513}\) and \(2048\eta\).
The second sums cost at most \(2^{-14}U Z_h\) and \(2^{-14}Z_h\),
respectively, by the exponential bound and the upper limit on \(z_t^0\).
Collecting the costs, using \(Z_h\le z/(1-2^{-14})\)
and \(U z>2^{-22}\), gives
\[
 \|N-\widetilde n\|\le(1+2^{-9})\widehat a+2^{-10}Uz,\qquad
 |Z-z|\le(1+2^{-9})\widehat b+2^{-10}z .
\]
For the first inequality the coefficient before converting \(Z_h\)
to \(z\) is at most
\(2^{-13}+2^{-12}(1+2^{-13})+2^{-14}\), below \(2^{-11}\).
The small additive discrepancies above fit the remaining slack.

## Certifying the actual return

Let \(y\) be the BF16 return after binary32 RN division by \(z_j\).
With \(\epsilon=2^{-8}(1+2^{-7})\), the narrowing and division give
\[
 \|\widetilde n-zy\|\le \epsilon L+2^{-87},\qquad
 \|y\|\le (1+2^{-7})L/z .
\]
Indeed the relative cost is at most \(2^{-8}+(1+2^{-8})u\),
and the absolute cost, including subnormals in either format,
is at most \(2^{-132}\sqrt{128}\,z<2^{-96}\) in numerator units.
This also fits the second inequality since \(L>2^{-58}\).

Use the following expressions, with \(L,z,\widehat a,\widehat b\)
regarded as their stored binary32 values and \(\tau_\mathrm{up}\)
the upward rounded tolerance.
\[
\begin{split}
a&=(1+2^{-9})\widehat a+2^{-10}Uz+\epsilon L+2^{-87},\\
b&=(1+2^{-9})\widehat b+2^{-10}z+2^{-95},\\
c&=(1+2^{-7})L/z+\tau_\mathrm{up},\\
p&=(1+2^{-11})\operatorname{fl}((a+c b)/(V_*z)).
\end{split}
\]
All operations here are nonnegative. Expanding products over sums
costs fewer than 32 factors \(1-u\) per term, including division,
rounding the denominator upward in the worst case, and applying the
final guard factor. The size floors \(z>2^{12}\), \(U,V_*\ge2^{-34}\)
and \(L>2^{-58}\) keep the final arithmetic normal. A tiny nonzero
reduction of coefficients, if subnormal, adds at most \(2\eta\)
underflow error upon multiplication by \(1+2^{-9}\), absorbed in
the slack on \(2^{-10}Uz\) and \(2^{-10}z\).
Thus the computed pressure dominates
\[
 {\,\|N-zy\|+(\|y\|+\tau)|Z-z|\,\over V_* z}.
\]
If it passes, then \(pV_*\le\tau\) and
\[
 \|N-Zy\|\le pV_* z-\tau |Z-z|
             \le pV_*(z-|Z-z|)\le pV_*Z .
\]
Division by the positive dense \(Z\) proves the desired bound on
the actual output. No selection rule is assumed in this proof.
Replacing a tile only changes the set of partials and the common
pivot. The same proof applies afresh at every stopping point.

## Sealing and replay

The original BF16 operands are needed at seal time. The host uses
outward norm bounds and binary64 arithmetic for residual matrices.
When a binary64 subtraction rounds, the true residual matrix differs
from its computed one by at most \(2^{-52}\) times its entrywise
absolute value. The spectral perturbation is bounded by the
Frobenius perturbation, at most \(\sqrt{32}\,2^{-52}\) times the
computed operator norm. Inflation by \(1+2^{-48}\) covers this and
the final multiplication. All fields are rounded up to binary32.

The inherited spectral routine uses four Gram powers after exact
power-of-two normalization. For inner dimension \(k\le128\), entry
peak \(b\), and 32 output rows the binary64 rounding radius for
the whole Gram in Frobenius norm is below
\(32k b^2 2^{-43}+2^{-900}\) including underflow. This follows
from the sum-of-products bound with binary64 unit roundoff
\(2^{-53}\). At each step use
\(\|X\|_{\rm op}^2\le\|\operatorname{fl}(XX^\mathsf T)\|_{\rm op}
+\|\operatorname{fl}(XX^\mathsf T)-XX^\mathsf T\|_{\rm F}\).
Start with a Frobenius bound at the last power and take outward
square roots with the respective radii. This remains valid if
rounded Gram matrices lose symmetry. Entry sizes after normalization
stay below \(2^{100}\) through the last power.

The pilot's independent dense audit uses exact integer score shifts.
The separate panel replay uses an outward binary64 dense score and
exponential audit with a lower-weight numerator, independent of the
integer proxy. Its vector rounding radius uses \(2^{-35}\) times
upper mass times maximum real value norm, covering up to 65,537
binary64 roundings per term. It separately charges the sum of
weight widths times that norm and \(2^{-900}\) for underflows.
The actor receives none of the dense audit values when choosing reads.
