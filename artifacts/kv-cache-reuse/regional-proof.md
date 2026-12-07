# A weighted-RMS certificate for regional reuse

Let \(w_i>0\) be the current unnormalized dense-attention weights and let
\(a_i>0\) be weights whose numerator and denominator the reader can
recover from regional summaries and paid rows. Put \(t_i=a_i/\sum_j a_j\),
\(r_i=w_i/a_i\), \(A=\sum_i t_i r_i\), and \(B=\sum_i t_i/r_i\). The true
probabilities are \(p_i=t_i r_i/A\). Set \(M^2=\sum_i p_i\|v_i\|^2\).
The weighted-RMS error of the surrogate output satisfies

\[
\left\|\sum_i(p_i-t_i)v_i\right\|
\le M\sqrt{\sum_i p_i(1-t_i/p_i)^2}
= M\sqrt{AB-1}.
\]

The inequality uses vector Cauchy–Schwarz with measure \(p\). The equality
uses \(\sum_i t_i^2/p_i=AB\). If \(|\log r_i|\le d_R\) on region \(R\),
then \(r_i+r_i^{-1}\le 2\cosh d_R\) there. AM–GM yields

\[
AB\le \left(\sum_R t(R)\cosh d_R\right)^2.
\]

Give opened rows \(a_i=w_i\), so their \(d_R=0\). For an immutable
unopened region with an earlier query \(q_0\), a center \(c_R\), and
\(\|k_i-c_R\|\le \rho_R\), use the old exponential weights multiplied
by \(\exp((q-q_0)^\top c_R/\sqrt{D})\). The exact bound is
\(d_R=\|q-q_0\|\rho_R/\sqrt{D}\). One old mass and one old weighted
numerator per head suffice to construct the surrogate. Substitution
gives the stopping rule below for tolerance \(\epsilon\).

\[
  \sum_{R\ {\rm unopened}}t(R)(\cosh d_R-1)
  \ \le\ \frac{\epsilon^2}{1+\sqrt{1+\epsilon^2}}.
\]

Each replacement uses the actual mass of the opened region when
recomputing the denominator of \(t\). A finite implementation must
enclose the old mass and numerator, the score change and the rounding
of its returned vector. The replay measures this rule in binary64
with free exact-operand calibration of older statistics. Its oracle
also receives the current within-region residual extrema. It is a
regime diagnostic. [Replay](ratio_summary.py)

With \(t=(1/2,1/2)\), \(r=(2,1/2)\), \(p=(4/5,1/5)\), and scalar values
\((3/8,-3/2)\), both inequalities give \(3/4\) and the normalized error
attains it. If the two rows instead have the same key and \(a_i=w_i\),
their count and exact value sum suffice for every query. More generally
a family of queries in a fixed subspace can identify keys with equal
projections onto that subspace. For each such class store its count,
one projected key, and its value sum. Append updates one record. If
there are \(g\) classes of fixed width, a query reads \(O(g)\) such records
and obtains exact ideal-arithmetic attention. The sublinear regime
requires \(g=o(n)\) with the costs of finite sums, class membership, and
the projected-key representation charged. A covered region can carry
all the ordinary attention mass.

## Earlier maxima, whole blocks and finite samples

For a nonnegative scale \(\alpha\), put \(q=\alpha q_0+\Delta\). Stored
outward old score maxima and log mean masses transport by adding the
enclosure of \(\Delta^\top k/\sqrt D\). For the mass term, Jensen gives one
endpoint of \(\log E[(\exp s_0)^\alpha]\) and the pointwise maximum of
\(\exp s_0\) gives the other. Their roles swap at \(\alpha=1\). Additive
bounds for a signed combination of old directions use an old minimum
where its coefficient is negative. The static and transported enclosures
can be intersected on the same immutable ownership and version. The
FP32 temporal helper was audited on recorded finite enclosures. Outside
that range, an overflowing header or unusable scale requires an
unrestricted bound or a fallback. [Transport](temporal/temporal_bound.py)

For real independent uniforms shared by the six heads, set
\(T_i=-\log(1-U_i)\). The minimum in a region of \(b\) rows has rate \(b\).
Given this minimum, the winning child is drawn with probability
proportional to its size. The other child starts at the parent minimum
plus an independent exponential variable with rate equal to its size.
This conditional law supplies a single implicit random field across
thresholds. A cap is useful only when its high weight times the region
size is small relative to the threshold. The live replay builds the
threshold scale from the paid tail, and checks the completed field
and dense stopping rule separately. Its finite pseudorandom generator
has an audited empirical coupling on the captured calls. The continuous
ideal-law argument supplies the probabilistic guarantee. [Clock proof](../kv-lazy-tree/proof.md) · [Live traversal](live_clock.py)

A block of true mass \(W_R=\sum_R w_i\) can instead represent one
Poisson-sampling atom. Its value is \(\mu_R=\sum_Rw_iv_i/W_R\), while
its contribution to the reference weighted RMS uses
\(E_R=\sum_R w_i\|v_i\|^2\). Equal-weight values \(+1,-1\) have
\(\mu_R=0\) and \(E_R=1\). The atom variance bounds use the mean and
the confidence bound on the reference scale uses the second moment.
The block replay grants exact mass discovery and the pivot as diagnostic
inputs, and reads all raw K/V rows in every sampled block. [Block replay](block_sampling.py)
