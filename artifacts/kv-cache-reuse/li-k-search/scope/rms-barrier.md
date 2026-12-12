# A growing-dimension boundary for the original RMS target

This is a direct adaptation of the Orthogonal Vectors reduction to the exact
error metric used in this repository. It is a boundary of the proposed search,
not a claim of a new general attention hardness theorem. Existing attention
hardness work treats constant approximation, preprocessing and other error
metrics; the small reduction below spells out the original weighted RMS,
finite BF16 values, a 64-row retained window and actual FP32 answers.
[Haverbeck et al., Sections 3–4](https://arxiv.org/abs/2609.37261) ·
[Alman and Song, Theorem 4.6](https://arxiv.org/html/2302.13214v2#S4.SS3) ·
[Huang and Chen, Section 3.2](https://arxiv.org/abs/2611.06055)

## Precisely what is excluded

Assume the bounded-error randomized Orthogonal Vectors hypothesis: for every
fixed \(\xi>0\), there is a constant \(c\) such that no randomized algorithm
with success probability at least \(2/3\) on every input decides bichromatic
OV on two \(m\)-point Boolean sets of dimension
\(\lceil c\log_2 m\rceil\) in \(O(m^{2-\xi})\) time. This is an explicit
assumption about the charged computational model. We do not infer it merely
from a deterministic hardness conjecture.
[A statement of these randomized quantifiers, Section 8.3](https://arxiv.org/abs/2611.17050)

Under that assumption there cannot be one attention data structure with all
of the following properties, uniformly through dimension \(d=O_c(\log n)\):

* expected preprocessing \(n\operatorname{poly}(d,b,\log(n+1))\);
* expected query time \(n^{1-\gamma}\operatorname{poly}(d,b,\log(n+1))\)
  for a fixed \(\gamma>0\), chosen independently of dimension;
* on every fixed input and query, probability at least \(0.95\) of returning
  an actual vector \(x\) with \(\|x-o\|_2\le M/20\), where \(o\) is the
  original softmax mean and \(M\) its original weighted value RMS.

The guarantees concern every query in a fixed query sequence, as for an
ordinary reusable data structure. Work includes source reads, construction,
arithmetic, outputs and randomness. The bound applies even if appends are
never used after the initial cache has been built. Polylogarithmic key/query
encoding widths and values in \(\{0,e_1\}\) suffice for the reduction.
The first two bounds may instead have constants depending on a fixed \(c\),
provided their exponent saving remains the same \(\gamma\) for every \(c\).

## The scalar signal

Take two \(m\)-element Boolean sets \(A,B\), for \(m\ge2\). Pad their
dimension to the square \(d=\lceil\sqrt{\lceil c\log_2m\rceil}\rceil^2\)
and put \(r=\sqrt d\in\mathbb Z\). Pad the pool length to the next multiple
of 128 by duplicating any original key, retaining its original identity.
The pool size \(N\) obeys \(m\le N\le m+127\). Use its padded Boolean
vectors as physical keys and assign **every pool value** \(e_1\). Append
64 zero keys with zero values as the retained window. A value coordinate is
therefore always an exactly representable BF16 zero or one.

For \(b\in B\), put
\[
 L=3\lceil\log_2(m+128)\rceil,\qquad q=-Lr b.
\]
All physical key and query coordinates are integers and hence lie on the
fixed lattice \(2^{-133}\mathbb Z\). The attention score is exactly
\(-L\langle a_i,b\rangle\). The window makes the maximum score zero.
Let
\[
 P_b=\sum_{i\text{ in pool}}e^{-L\langle a_i,b\rangle},\qquad
 t_b=\frac{P_b}{64+P_b}.
\]
Then \(o_b=t_b e_1\) and, crucially, \(M_b^2=t_b\).

If some original key is orthogonal to \(b\), then \(P_b\ge1\) and
\(t_b\ge1/65\). On a successful output,
\[
 x_1\ge t_b-\sqrt{t_b}/20\ge1/65-1/(20\sqrt{65})>1/128.
\]
The middle function is increasing for \(t\ge1/65\). The final strict
inequality can be checked without irrational arithmetic by squaring the
positive difference \(1/65-1/128\).

If there is no orthogonal key, every pool weight is at most \(e^{-L}\),
which is less than \(2^{-L}\le(m+128)^{-3}\). Hence
\[
 0<t_b\le\frac{1}{64(m+128)^2}<\frac{1}{64\cdot129^2}=:t_0.
\]
On a successful output, \(x_1\le t_b+\sqrt{t_b}/20\le
t_0+\sqrt{t_0}/20<1/128\). This strict inequality also has a rational
squared check. Reading the first emitted FP32 word and comparing it to the
exactly representable threshold \(1/128\) therefore decides whether the
query has an orthogonal partner. The reduction never needs to find or report
the partner, estimate \(M\), compute an exponential, or compute the dense
attention output itself.

## Paying for amplification and preprocessing

Run \(s=3\lceil\log_2(12m)\rceil+1\) independent copies of the structure,
including independent construction randomness. Ask the same fixed list of
\(m\) queries of every copy. For each query, take a majority of the Boolean
decisions \(x_1>1/128\). Copies are independent even if answers within a
copy are correlated across queries. For the number \(F\) of failed copies,
\[
 \Pr(F\ge s/2)\le\frac{(1.05)^s}{2^{s/2}}<(3/4)^s<1/(12m).
\]
The first inequality is Markov's inequality applied to \(2^F\). A union
bound over the fixed queries leaves probability less than \(1/12\) that
any majority is wrong. Declare a bichromatic pair iff any majority is
positive. The reduction pays for all copies and all queries, with expected
work
\[
 \widetilde O_c(m^{2-\gamma}+m).
\]
The two input families, the padded source, the queries and every copied
index are included. The value dimension and input bit lengths add only
polynomial logarithmic factors. Cut off the entire simulation after 12
times a uniform per-input expected-work upper bound, adding at most
\(1/12\) to its failure probability. The resulting bounded-error algorithm
has worst-case truly subquadratic time. Choose
\(\xi=\min(\gamma/2,1/2)\) before the hypothesis supplies \(c(\xi)\);
the logarithmic factors and linear term are then absorbed into
\(O_c(m^{2-\xi})\), a contradiction.

## Interpretation

This argument concerns the attention output itself, unlike the
[exact-hit reduction](growing-dimension.md), which used zero values and
derived hardness specifically for reporting the marked sample. It explains
why a dimension-independent polynomial saving for unrestricted scores is
an ambitious target even at a fixed 5% original-RMS tolerance.

It does not exclude a fixed-dimensional theorem, a dimension-dependent
exponent, \(n/\log n\) query work, a restricted score range, a restricted
family of caches, or better behavior on decoder traces. It is conditional
and prices near-linear construction. The cited literature establishes
other and in some cases stronger preprocessing/accuracy barriers under
its own assumptions; no priority claim is made for this specialization.

[Exact finite margin and reduction checks](rms_barrier.py)
