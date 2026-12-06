# Checked dense completion of one decoder head

Let \(N\in[1,65536]\), \(d=128\), and
\(M=\max_{1\le i\le N}\|v_i\|_2\). The reference is
\(y_*=\sum_i\operatorname{softmax}(qK^\top/\sqrt{128})_i v_i\) in
real arithmetic on the original BF16 words. The cache contains exactly
the visible rows, including the current row. Prefill is unchanged.

**Claim.** For every head recomputed by [the GPU fallback](dense_triton.py)
with a passing status, the stored BF16 return \(y\) satisfies
\(\|y-y_*\|_2\le M/128\). The pressure is \(1/128\) for nonzero values
and zero for all-zero values. This is a uniform bound, independent of
any seal metadata. The GPU admits finite BF16 inputs with
\(\max|q|,\max|K|\le2^{16}\) and either \(V=0\) or
\(2^{-100}\le\max|V|\le 2^{100}\). Individual entries may be subnormal.
This includes the full [integer reader domain](../../rekv-solve/spark/integer/proof.md).

## Contract and dispatch

A nonnegative pressure at most the binary32 number with bits
\(\mathtt{3d4ccccc}\), strictly below \(1/20\), preserves the incoming
output. This requires a **fresh certificate** from the reader on the
same operands. Forced mode recomputes every head. An unordered, large
or negative pressure triggers recomputation. The tile kernel snapshots
the decision once per head for the merge so that writing a new pressure
cannot race a different output block's decision. Input and scratch
buffers must remain valid and be used on an ordered stream. A graph
replay must refresh its inputs and incoming certificate together.

The recomputation tests sign-cleared BF16 word maxima, including on
rows with zero computed weight. A too-large query or key sets a tile's
field to 32767. Nonfinite value words have magnitude codes at least
32640. The largest field over all tiles must be zero or in
\([27\cdot128,227\cdot128]\). A failed test poisons the output with
NaNs and writes infinite pressure. Consumers must enforce the passing
status after both launches. An out-of-domain seal can skip the packed
reader entirely and request a forced dense read.

The argument assumes exact widening, ordinary round-to-nearest
binary32 and binary64 operations with gradual underflow, no fast math,
the given sum groupings, RN division, and nearest-even BF16 conversion.
The [CUDA 13.0 PTX conversion contract](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#data-movement-and-conversion-instructions-cvt)
and [base-2 exponential contract](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#floating-point-instructions-ex2)
specify the operations used. The latter gives at most two ulps from
the correctly rounded value and returns one on zero. No floating MMA
is used. The compiled operations, source digests and observed errors
for the [correctness tests](test_dense.py) are in [the GB10 transcript](gb10.txt).
The proof is conditional on the arithmetic contract and correct compilation
and execution. Inspect generated code again for other builds.

## Scores

Write \(u=2^{-24}\), \(\eta=2^{-149}\) and
\(\gamma_j(u)=ju/(1-ju)\). An RN operation has error at most
\(u|x|+\eta\) on a finite exact result \(x\) in range. Expanding sums
into their leaves multiplies each term by its individual rounding
factors. At depth \(j\) their deviation from unity is at most
\(\gamma_j(u)\).

On each 64-row tile, use the FP32 branch when the product of the
largest absolute query and key entries is at most 128. The BF16 peak
product has at most 16 significant bits, so the comparison is exact
near 128. Underflow can occur only far below 128. A reduction over
16 channels followed by one over 8 partials takes at most 22 additions
per term. Include the operand product, rounding the temperature and
multiplying by it. The absolute error of each score is at most
\[
 \gamma_{25}(u)\sqrt{128}\,128+2^{10}\eta<0.0022.
\]
The absolute term covers underflow from the products, additions and
scaling, since there are fewer than 300 operations with amplification
below two. Scores are then widened exactly.

Otherwise multiply and sum in FP64 and scale by the binary64 constant
with bits \(\mathtt{3fb6a09e667f3bcd}\). The corresponding FP32 constant
has bits \(\mathtt{3db504f3}\). Both are RN values of \(1/\sqrt{128}\),
as can be checked by squaring their rounding-bin endpoints. Every
BF16 product is exact in FP64. Nonzero operations here are normal
since the dots sum multiples of \(2^{-266}\). Even a sequential
reduction costs at most
\[
 \gamma_{130}(2^{-53})\sqrt{128}\,2^{32}<0.00071.
\]

For an arbitrary score vector \(x\) and perturbation \(\delta\), let
\(f(t)=\sum_i\operatorname{softmax}(x+t\delta)_i v_i\). With
expectations under those same weights,
\[
 f'(t)=\mathbb E[(\delta-\mathbb E\delta)v],\qquad
 \|f'(t)\|_2\le M\sqrt{\operatorname{Var}(\delta)}
              \le M\|\delta\|_\infty .
\]
Integrating from zero to one charges at most \(0.0022 M\) for **all**
score errors together, including mixtures of both branches.

## Weights, sums and BF16 return

Let \(x_i\) be the emitted FP64 scores, \(m_t\) their tile maxima and
\(m=\max_t m_t\). Take each difference in FP64 before converting it
to FP32. For either exact shift \(r=x_i-m_t\) or \(m_t-m\), set
\(\lambda=\exp(r)\) and let \(a\) be the implemented factor. Then
\[
 |a-\lambda|\le 2^{-15}\lambda+2^{-110},\qquad 0\le a\le1.
\]
For \(r\in[-81,0]\) and an untruncated factor, subtraction, conversion,
the rounded \(\log_2 e\) and multiplication perturb the natural
exponent by at most \(81\gamma_4(u)+2^{-140}<0.000020\).
The exponential remains normal and contributes less than \(16u\)
relative error including correct rounding and the two-ulp allowance,
even at a binade transition. Clipping to \([0,1]\) cannot increase
error. A rounded shift below \(-80\) implies \(r<-79\), where
\(\lambda<2^{-110}\). Every \(r<-81\) takes this zero branch.
Masked padding contributes zero.

Write \(w_i=\exp(x_i-m)\), \(Z=\sum w_i\ge1\), \(F=\sum w_i v_i\),
and \(b_i\) for the exact product of the two implemented factors.
Expanding the product using the preceding bound gives
\[
 \sum |b_i-w_i|\le (2\cdot2^{-15}+2^{-30})Z+3N2^{-110}
 <2^{-13}Z.
\]
The pivot row has both factors equal to one.

Let \(n_j,z_j\) denote the actual FP32 numerator and denominator
for output coordinate \(j\). Summing the 64-row products, scaling each
tile and summing up to 1024 tiles gives at most 1090 relative rounding
factors per leaf. The absolute underflow charge per coordinate is
below \(2^{20}\eta\) since there are fewer than \(2^{18}\) operations
and each remaining multiplier after a rounding is at most one apart
from the RN factors. Intermediate weighted sums are below \(2^{117}\)
in magnitude. For \(M>0\), the norm version of the leafwise estimate
and the preceding discrepancy yield
\[
 \|n-F\|_2\le
 \big[2^{-13}+\gamma_{1090}(u)(1+2^{-13})\big] MZ
 +\sqrt{128}\,2^{20}\eta < 2^{-12}MZ .
\]
Indeed each value vector suffers coordinatewise relative perturbations
bounded by the same maximum, so its norm error is bounded by that
maximum times its norm. Also \(M\ge2^{-100}\).
Using scalar ones in place of values gives
\(|z_j-Z|<2^{-12}Z\) in every block.

For the exact componentwise ratio \(r_j=n_j/z_j\), use
\(r_j-F_j/Z=(n_j-F_j-(z_j-Z)F_j/Z)/z_j\).
Since \(\|F/Z\|_2\le M\), the ratio error is at most
\(2\cdot 2^{-12}M/(1-2^{-12})<0.00049 M\).
Division and final narrowing charge at most
\[
 [2^{-8}+(1+2^{-8})u]\,1.00049 M
 +\sqrt{128}\,(2^{-133}+2\eta)<0.00392 M .
\]
The sum \(0.0022+0.00049+0.00392<1/128\) proves the claim.
When \(M=0\) every numerator vanishes and the positive denominator
gives an exact zero return.

## Independent check and broader CPU fallback

[The CPU verifier](dense.py) accepts finite BF16 words and either
checks the supplied BF16 return or generates a candidate. It uses
[exact integer dot differences and directed exponential bounds](../../../scripts/kv_cert_intervals.py)
at the true maximum. This avoids cancellation from a huge common pivot
even beyond the GPU input cap. For lower and upper weights \(l,h\),
bound their sums by \(Z_l,Z_h\) and enclose \(M\) by \(M_l,M_h\).
The binary64 center \(c=\operatorname{fl}(\sum l_i v_i)\) has distance
from the true numerator at most
\[
 R=(2^{-35} Z_h+\sum (h_i-l_i))M_h+2^{-900}.
\]
Here \(2^{-35}>\gamma_{65537}(2^{-53})\) and the additive pad covers
binary64 underflow from all products and sums. The weight-width term
uses the triangle inequality. Bound each coordinate of \(c-Zy\)
over \(Z\in[Z_l,Z_h]\) by the larger endpoint distance, then take an
outward norm, add \(R\), and divide by a lower bound on \(Z_l M_l\).
Zero values require an exactly zero output. A failed certificate raises.
This slow CPU path supports a wider input range than the device kernel
and is separate from the resident GPU graph.

A finite BF16 input need not admit *any* valid BF16 return. Two equally
weighted scalar values 0 and \(2^{-133}\), with other coordinates zero,
have midpoint \(2^{-134}\). The smallest achievable normalized error
is \(1/2\). A universal positive status on finite BF16 would be unsound.

Run the tests from the repository root. The second command requires CUDA.

~~~sh
PYTHONPATH=scripts python3 -B artifacts/rekv-engineering/arithmetic/test_dense.py
PYTHONPATH=scripts python3 -B artifacts/rekv-engineering/arithmetic/test_dense.py --cuda
~~~
