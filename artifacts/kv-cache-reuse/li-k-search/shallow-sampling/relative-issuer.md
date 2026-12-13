# Relative halfspace counts for a deterministic native attention output

Fix the rational 128-dimensional input and bit model of the [shallow sampling theorem](proof.md), a rational \(63/64<\beta<1\), a fixed number of heads \(H\), and finite BF16 value coordinates. Write \(D_h=\sum_iw_{hi}\), \(o_h=\sum_iw_{hi}v_i/D_h\), \(M_h^2=\sum_iw_{hi}\|v_i\|_2^2/D_h\) with the original physical weights. An index with the same asymptotic writer and space bounds returns deterministic nearest-even FP32 coordinates satisfying
\[
              \|x_h-o_h\|_2<0.019M_h
           \quad (M_h>0),\qquad x_h=0\quad(M_h=0)
\]
on every head. Worst-case query bit work and aligned 128-byte backing accesses are each \(O_{H,\beta}(n^\beta\operatorname{poly}(b_K+b_Q+\log(n+1)))\). In addition, the all-row relative count structure alone gives a paid normalization for the sampled issuer with its original \(H2^{18}\) per-head expected-hit budget.

The deterministic issuer uses a fixed finite alphabet in each value coordinate. The construction keeps only observed value buckets, but the constants can depend on the full BF16 alphabet and on the constants compiled for the geometric tree. Approximation accuracy is fixed in these bounds. No native measurements or exact dense signed sums enter the statement.

## Certified relative counts

For a fixed rational \(0<\eta\le1/2\), rerun the [sample and capacity construction](geometry.md) with discrepancy target \(\delta=\eta/(2r)\). At each trial \(r\), choose the temporary depth satisfying \(r(2D_{\rm geom}+1)2^{-\ell}\le\delta/2\) for lifted dimension \(D_{\rm geom}=129\). Choose the sample size \(L\) divisible by \(r\), exceeding \(r\), with \(M_{\rm groups}/L\le\delta/2\). The same deterministic quota argument bounds all the required discrepancies by \(\delta\le1/(4r)\), so the Hall assignment and effective termination search for the shallow tuple apply. Use one set of compiler constants and \(L\) for all trees of this supplement.

At a dense node containing \(m\) rows and \(s>L/r\) sample successes, let \(N\) be the true closed-halfspace count there. Return \(ms/L\). The certified discrepancy gives \(N>m(1/r-\delta)\) and
\[
           |ms/L-N|\le\delta m
                     \le \frac{\eta}{2-\eta}N\le\eta N.
\]
For sparse nodes add the counts of fully accepted children and recurse on the same uncertain children. Raw leaves and fully accepted spans give exact counts. The terminal populations are disjoint. Summation yields \((1-\eta)N(h)\le\widehat N(h)\le(1+\eta)N(h)\) for every rational closed cut, including \(N(h)=0\). There is no probability of a published count estimate violating this bound. Estimates are exact rationals of denominator dividing \(L\), with integer part \(O(n)\). Query time and address charges are those of the superset proof. Relative approximate halfspace counting and the shallow/deep recursion have prior geometric constructions. [Aronov and Sharir, Theorem 2.1 and Algorithm 1](https://doi.org/10.1137/080736600)

## Nonnegative differences of coefficients

Take \(\eta=1/512\), suppress the head, and recover the exact rational maximum \(a\) with the all-row witness index. Each source deficit \(a-A_i\) is nonnegative. Let \(p=\operatorname{bitlength}(n)+32,\ u=2^{-p},\ h=1/32,\ J=512p\). For \(j=1,\ldots,J\), compute a nonnegative downward dyadic approximation of denominator \(2^p\) to \(e^{-jh/\sqrt{128}}\) within \(2u\). For example, lower-enclose to absolute error \(u\), floor to the dyadic grid and clip at zero. Replace each lower coefficient by the running minimum through its index, calling the result \(g_j\). Earlier true coefficients are at least the current true coefficient, so this repair retains both error inequalities. Set \(g_{J+1}=0,\ b_j=g_j-g_{j+1}\ge0\). [Directed exponential arithmetic](../rational-inputs/proof.md#threshold-caps-and-shared-randomness)

On row \(i\), define the mathematical step weight
\[
        \widetilde w_i=\sum_{j=1}^J b_j\,{\bf1}\{A_i\ge a-jh\}.
\]
A deficit at most \(h\) has weight \(g_1\); a deficit in \(((j-1)h,jh]\) has weight \(g_j\). Below the last cut the step weight is zero. With \(\alpha=1/256\),
\[
       0\le e_i=w_i-\widetilde w_i\le w_i,\qquad
       e_i\le \alpha w_i+2u,\qquad
       \lambda=2nu/D<\lambda_0=2^{-31}.
\]
Indeed the relative loss inside a bin is at most \(1-e^{-h/\sqrt{128}}<h/\sqrt{128}<1/256\), before coefficient approximation. For the discarded tail, \(Jh/\sqrt{128}=16p/\sqrt{128}>p\), so \(w_i<u\). The last inequality uses \(D\ge1\) and \(n<2^{\operatorname{bitlength}(n)}\).

For a fixed set of original rows \(I\), query its relative counter at \(A_i\ge a-jh\), each time using the same global \(a\). Let
\[
     W_I=\sum_{i\in I}\widetilde w_i,\qquad
     \widehat W_I=\sum_{j=1}^J b_j\,\widehat N_I(a-jh).
\]
Every coefficient is nonnegative, giving \(0\le(1-\eta)W_I\le\widehat W_I\le(1+\eta)W_I\). With two independently approximated cumulative *counts*, differencing the estimates at neighboring cuts can give a negative bin even when the true counts coincide. The coefficient differences above give a relative bound for \(W_I\) without requiring count monotonicity.

For the all-row set, write \(\widetilde D=W_{[n]},\ \widehat D=\widehat W_{[n]}\). Then
\[
  (1-\eta)(1-\alpha-\lambda_0)D<\widehat D\le(1+\eta)D .
\]
In particular \(\widehat D>0\). Taking
\[
     U=\frac{\widehat D}{(1-\eta)(1-\alpha-\lambda_0)}
\]
gives \(D\le U<(33/32)D\) by rational arithmetic. Using the least power of two at least \(U/(H2^{18})\) recovers \(D/(H2^{18})\le\tau<(33/16)D/(H2^{18})\) in the earlier issuer. This choice fits the continuous and finite IID moment, bias and rounding arguments at the improved search exponent and uses an expected at most \(H2^{18}\) true pool hits per head. Only the all-row tree, geometric cuts and deterministic coefficient preparation are required for this threshold. [Sampled issuer](proof.md#a-paid-one-level-threshold-and-fp32-output) · [Reviewed finite-input accounting](../rational-inputs/finite-marks.md#biased-finite-grid-ht-and-the-native-certificate)

## Finite-value buckets and a signed vector

For each value coordinate \(t=1,\ldots,128\) and each observed finite BF16 word \(z\), group original rows \(I_{tz}=\{i:v_{it}\text{ has word }z\}\). Write \(v(z)\) for the exact dyadic value, treating both signs of zero as numerical zero. Build a relative count tree over the lifted key-and-ID rows of each nonempty group in each chronological block. For a query, obtain \(\widehat W_{I_{tz}}\) using the nonnegative coefficient formula and the shared maximum. Form
\[
       \widehat N_t=\sum_z v(z)\widehat W_{I_{tz}},\qquad
       \widetilde N_t=\sum_i \widetilde w_i v_{it}.
\]
By the per-group relative guarantee,
\[
\begin{aligned}
 |\widehat N_t-\widetilde N_t|
   &\le \eta\sum_iw_i|v_{it}|,\\
 \|\widehat N-\widetilde N\|_2^2
   &\le \eta^2 \sum_t D\sum_iw_iv_{it}^2
    =\eta^2D^2M^2.
\end{aligned}
\]
The second line uses Cauchy–Schwarz in each coordinate. Cancellation between large opposite values is permitted.

For the deterministic weight approximation, split \(e_i=r_i+s_i\) with \(r_i=\min(e_i,\alpha w_i)\). Then \(0\le s_i\le\min(w_i,2u)\). Since \(\sum_iw_i\|v_i-o\|^2\le DM^2\), the \(r_i\) term contributes at most \(\alpha DM\) to \(\|\sum_i e_i(v_i-o)\|\). For the \(s_i\) term, weighted Cauchy–Schwarz and \(\sum s_i^2/w_i\le\sum s_i\le2nu\) give at most \(\sqrt\lambda DM\). Consequently
\[
 \|\widetilde N-\widetilde D o\|\le(\alpha+\sqrt{\lambda})DM.
\]
Also \(|\widehat D-\widetilde D|\le\eta\widetilde D\le\eta D\), and \(\|o\|\le M\). Putting the three errors together gives
\[
 \left\|\frac{\widehat N}{\widehat D}-o\right\|
 \le
 \frac{\alpha+\sqrt{\lambda_0}+2\eta}
      {(1-\eta)(1-\alpha-\lambda_0)}\,M .
\]

Clamp each coordinate of the rational output to the closed interval between the most negative and most positive finite BF16 values. Each \(o_t\) lies in this interval by positivity of the original weights, so clamping does not increase its error. Issue the nearest-even FP32 word to each clamped rational. The supplement's `nearest_word` implementation retains a negative sign on underflow to zero; an exactly zero rational is emitted as positive zero. The reviewed BF16-grid lemma gives \(\|\mathrm{RN}_{32}(o)-o\|\le2^{-17/2}M\), including subnormals and zero. The clamped coordinates are within finite FP32 range, so nearest-word optimality and the triangle inequality give a final factor at most twice the displayed ratio bound plus \(2^{-17/2}\). Substituting \(\sqrt{\lambda_0}<2^{-15}\) and \(2^{-17/2}<1/350\) makes the factor strictly below \(19/1000\). When \(M=0\), positive original weights force all values to vanish, and the output is zero. [Original-RMS rounding proof](../../rolling-pilots/length-scaled-regions/paid-query/proof.md#actual-fp32-certificate) · [Exact rational-to-FP32 implementation used here](check_issuer.py) · [Signed-zero link correction](signed-zero-correction.md)

## Storage and query accounting

The finite alphabet has at most \(F=2^{16}\) words. Scan the keys and all value coordinates once per rebuilt block and partition them into observed nonempty lists. A row enters one list in each coordinate, in addition to the all-row tree. Group directories and temporary lists are paid. A count-only tree can use local slot numbers and retain original identifiers for its lifted keys. It needs no reverse table indexed by all \(n\) possible external rows in each group. For a block of \(m\) rows the total row copies are \(129m\), all stored with \(O(b_K+\log(n+1))\)-bit key and address fields up to fixed multiplicities. The fixed-input expected build bounds sum over groups and over the binary carries, giving \(O(n\operatorname{poly}(b_K+\log(n+1)))\) total writer work and accesses. Current index size is \(O(n(b_K+\log(n+1)))\) bits. Each published estimate still satisfies its query guarantee on every tape.

In each coordinate the group sizes \(m_z\) sum to \(m\), hence \(\sum_z m_z^\beta\le F^{1-\beta}m^\beta\). Every nonempty directory entry costs at least one unit already covered by this sum. Sum additionally over the fixed 128 coordinates, the all-row tree, \(J\) rational cuts, fixed heads and the chronological blocks. All count queries, source and pointer fetches, accumulation, and output conversion fit the stated worst-case query bound. In particular each \(\widehat W_I\) has denominator dividing \(L2^p\), since the same constant \(L\) is used by all compiled count trees. The value words are exact multiples of \(2^{-133}\), so the signed sums share a denominator dividing \(L2^{p+133}\). Their magnitude, bit width, clamp and nearest-even comparisons use polynomial work in \(b_K+b_Q+\log(n+1)\). All accessed words pay for their covering lines.

## Finite checks

The [exact checker](check_issuer.py) verifies count-to-mass transfer with nonmonotone approximate counts, signed cancellation, a subnormal tie, zero mass in bins, threshold powers across boundaries, and the rational inequalities in the proof. It uses an exact scalar FP32 conversion and high-precision directed rational enclosures of selected physical weights. [Expected results](issuer-receipt.json) · [Supplement and core hashes](ISSUER-SHA256SUMS)

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/shallow-sampling/check_issuer.py | diff -u artifacts/kv-cache-reuse/li-k-search/shallow-sampling/issuer-receipt.json -
sha256sum -c artifacts/kv-cache-reuse/li-k-search/shallow-sampling/ISSUER-SHA256SUMS
~~~
