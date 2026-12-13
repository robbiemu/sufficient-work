# What this construction adds to the fixed-dimensional attention literature

The deterministic output theorem is an explicit construction under the repository's
paid bit and backing-access model. Its qualitative fixed-dimensional upper bound
has direct predecessors. The original RMS metric and the requirement to emit FP32
words do not by themselves separate it from sufficiently accurate additive attention.
The original finite-format dictionary caveat remains necessary too.

## Direct predecessors

[Gupta, Huang, Saha, Xu and Ye, *Subquadratic Algorithms and Hardness for Attention
with Any Temperature*, ICLR 2026](https://proceedings.iclr.cc/paper_files/paper/2026/hash/8a01099096c85890b1d1aff3c6b4ea56-Abstract-Conference.html)
was first posted as arXiv:2505.14840 in 2025. In the **proceedings version**,
Theorem 3.1 invokes Matoušek's weighted simplex range structure. Lemma 3.5 and
Appendix Lemma A.4 preprocess keys with value-weighted monomials, locate an
approximate maximum, and aggregate a polynomial approximation over a logarithmic
window of scores. At fixed dimension the per-query arithmetic term is
\(\widetilde O(n^{1-1/d})\), with further precision factors. The preprocessing
weights depend on keys and values, not on a particular future query. Although
the headline theorem evaluates a whole attention matrix, its data structures
are directly relevant to a fixed cache and subsequent queries.

[Huang and Chen, *Softmax Attention with Any Temperature in Fixed Dimension:
Matching the Best Known Maximum-Inner-Product Bounds*, 2026](https://arxiv.org/abs/2611.06055)
provide bit-complexity accounting and stronger **batch** bounds. Their Theorem 1.1
has expected cost
\[
 \widetilde O((mn)^{k/(k+1)}+m+n),\qquad k=\lfloor d/2\rfloor,
\]
for \(m\) queries and \(n\) keys, with factors polynomial in encoding length
and polylogarithmic in magnitude and inverse additive error. Setting \(m=1\) retains
the \(n\) term; it does not alone establish a sublinear query against a previously
published index. Their geometric reporting tradeoffs also have their own
preprocessing costs. These distinctions matter when comparing access interfaces,
but they do not make general fixed-dimensional, arbitrary-temperature attention
a new subject here.

Classical partition trees already supply stronger geometric exponents than the
original \(1-1/500000\) proof. That deliberately loose proof has the benefit of
explicit finite integer predicates and writer checks. It is not an improvement
over the classical geometric exponent. [Chan, *Optimal Partition Trees*](https://tmc.web.engr.illinois.edu/optpt.pdf)

## Fine additive accuracy implies the original RMS and FP32 target

Let \(p_i>0\) be the exact normalized attention weights, with
\(\sum_i p_i=1\), and let the values be finite BF16 vectors. Write
\[
 o=\sum_i p_i v_i,\qquad M^2=\sum_i p_i\|v_i\|_2^2,
 \qquad a=2^{-133},\quad \delta=a/4096=2^{-145}.
\]
Every nonzero value vector has norm at least \(a\). The triangle inequality gives
\[
 \|o\|_2\le \sum_i p_i\|v_i\|_2
       \le M^2/a.
\]
Obtain a finite rational vector \(y\) with
\(\|y-o\|_2\le\delta\). Coordinatewise absolute error at most
\(\delta/16\) suffices for 128 coordinates. Clip each coordinate to the finite
BF16 magnitude box; this cannot increase distance from \(o\). This clipping also
ensures the subsequent nearest FP32 value is finite. Test the squared norm exactly.

If \(\|y\|_2\le2\delta\), emit zero. Its error obeys both
\(\|o\|_2\le3\delta\) and \(\|o\|_2\le M^2/a\), so, for \(M>0\),
\[
 \frac{\|o\|_2}{M}
 \le \frac{\sqrt{(3\delta)(M^2/a)}}{M}
 =\frac{\sqrt3}{64}<0.036.
\]
When \(M=0\), all values are zero, \(o=0\), and this branch necessarily applies.

Otherwise \(\|o\|_2>\delta\), hence \(M>\sqrt{a\delta}=a/64\).
Let \(z\) be coordinatewise nearest-even FP32 rounding of \(o\).
The original [rounding lemma](proof.md#actual-fp32-certificate) gives
\(\|z-o\|_2\le\kappa M\), where \(\kappa=2^{-17/2}\).
To see its small-magnitude step directly, for each coordinate
\(E_j=\sum_i p_i v_{ij}^2\) one has
\(|o_j|\le E_j/a\) and \(o_j^2\le E_j\). Nearest-word error in the
subnormal range has square at most
\(2^{-150}|o_j|\le2^{-17}E_j\); normal rounding has the smaller bound
\(2^{-48}o_j^2\). Sum over coordinates.

Emit \(x=\operatorname{RN}_{32}(y)\). Coordinatewise nearest-word optimality
means \(\|x-y\|_2\le\|z-y\|_2\). Consequently
\[
 \|x-o\|_2\le 2\delta+\kappa M,
 \qquad \frac{\|x-o\|_2}{M}
 <\frac1{32}+2^{-17/2}<0.036.
\]
This handles arbitrarily small positive \(M\), cancellation, subnormal outputs
and the zero-RMS case. It does not require finding a positive lower bound on \(M\).
For the fixed value format and dimension the required absolute precision is a
constant. An additive algorithm retains its own failure guarantee and its own
access or arithmetic model; this conversion does not silently strengthen either.

## Appropriate claim

The present deposit spells out an all-query integer index, charges maximum search,
each pointer and wide operand, chronological rebuilds, signed sums and actual
output rounding. It also supplies reproducible controls separating repeated-key
aggregation, exact encoding and geometric traversal. These are useful details of
an auditable construction. They do not warrant a first fixed-dimensional
sublinear-attention claim, and this note is not evidence that the construction
beats a practical decoder or an equally packed native baseline.

The deterministic vector does not materialize Li's requested sample identities.
That question needs a separate sampling interface and a cost for locating its
rows. [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)
