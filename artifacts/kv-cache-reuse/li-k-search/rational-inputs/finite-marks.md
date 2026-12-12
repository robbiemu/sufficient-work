# Shared independent finite marks

Keep the rational inputs, fixed \(H,d=128\), published prefix and pre-mark grid from the [rational theorem](proof.md). Let \(m=2^B\ge n\), with \(B\) itself charged in bit work. Each pool row now receives an independent uniform integer \(J_i\) from \(1,\ldots,m\), shared across the heads and all reached levels. Li's membership comparison uses the physical mark \(J_i/m\). Assume each supplied threshold is either an ordinary positive rational or one of the 161 default values \(2^{-j/4}\). The paid single-level issuer's power of two has an ordinary rational encoding of polynomial width.

**Candidate result.** All reached identities and rational dots have exactly this finite joint law. Conditional expected bit work and 128-byte backing-line accesses are each
\[
 O\!\left((n^\beta+|R|+\mathbb EZ)
 \operatorname{poly}(b+B+\log(n+1)+HG)\right).
\]
Here \(Z\) counts the distinct rows actually hit in this law. Every stored index and the append bounds are those of the rational theorem. The same result applies to any pre-mark log-evaluable threshold encoding for which \(w\ge (j'/m)\tau\) at a specified positive integer \(j'\le m\) is decidable in polynomial bit work. The positive probability of an atom on a comparison boundary makes this last condition relevant.

**Proof.** Write \(p=\min(1,w/\tau)\). Use the rational geometry of the main theorem to obtain the upper cap \(c\), with \(p\le c\le3p+\gamma\) for \(\gamma=2^{-\lceil\log_2(n+1)\rceil}\). The true and proposal probabilities are \(p'=\lfloor mp\rfloor/m\) and \(c'=\lfloor mc\rfloor/m\). They satisfy
\[
 p'\le c'\le3p'+\eta,\qquad \eta=\gamma+3/m,\qquad n\eta\le4.
\]
Take running maxima of caps along each head. The progressive algorithm uses only the dyadic caps to decide where to propose. If the old and new cutoffs on a span are \(s<t\), both multiples of \(1/m\), each untouched row independently enters with probability \((t-s)/(1-s)\). An entrant receives a uniform integer from \(ms+1,\ldots,mt\). Draw it exactly by rejection from a power of two, with expected \(O(B+1)\) random bits per entrant. An untouched row has its independent residual uniform on \(ms+1,\ldots,m\) until a later raise. The same gap sampler handles all survivors using rational operands of \(O(B+\log(n+1))\) bits, including the terminal gap. At a cutoff of one the next pattern is deterministic. The original common-slot overlay applies unchanged if two rational caps round to the same integer cutoff.

For each installed \(J\), the true comparison is \(w\ge \alpha\), \(\alpha=(J/m)\tau\). If \(\alpha=1\) compare the rational deficit with zero. If the deficit vanishes compare \(\alpha\) with one. For rational \(\tau\), \(\alpha\) is a rational with width \(O(b+B)\). For the default grid \(\alpha^4=J^4/(2^j m^4)\). This algebraic number \(\alpha\) has degree at most four and absolute logarithmic height \(O(B+1)\). Its conjugates have magnitude \(\alpha\le1\), and its primitive minimal polynomial's leading coefficient is at most \(2^j m^4\) by integer factorization of the displayed quartic. Its log can be enclosed as \(\log(J/m)-(j/4)\log 2\), with \(|\log\alpha|\le (B+40)\log 2\). Both \(\alpha=1\) and \(\alpha>1\) can be tested exactly from the rational or the quartic relation and \(\alpha>0\). With a nonzero deficit let \(\xi=-(a_h-A_{hi})/\sqrt d\). The field \(\mathbb Q(\alpha,\xi)\) has degree at most eight. Applying Nesterenko and Waldschmidt to \(\theta=\log\alpha\ne0,E=e\) as in the main proof bounds \(|\theta-\xi|\) below by \(2^{-O_d((1+b+B)^2)}\). Directed enclosures determine its sign in polynomial bit work. Each proposal needs one integer mark, with no construction of a length-\(m\) probability table. [Separation for ordinary rational thresholds](proof.md#exact-heavy-labels-for-explicit-thresholds) · [Nesterenko and Waldschmidt, Theorem 1](https://arxiv.org/pdf/math/0002047)

For a fixed head-level pair let \(C,X\) count full finite-tape proposals and true hits. At a single row, with \(u=4/3\), nested indicators give
\[
 \mathbb E u^{I_c-8 I_p}
 =1+c'/3+p'(u^{-7}-u)\le1+\eta/3 .
\]
The product over independent rows gives \(\mathbb E u^{C-8X}\le e^{4/3}\). Taking the maximum over preassigned pairs and using the final cap of each reached head bounds expected distinct proposals by \(8H\mathbb EZ+O(H(1+\log(HG+1)))\), as in the [reviewed stopped-count argument](../canonical/proof.md#cost-at-a-data-dependent-stop). The integers on entry implement the conditional distribution of a single complete iid finite tape. This also covers \(m=n\) when the smallest positive continuous cap can round to zero.

## Biased finite-grid HT and the native certificate

Use the paid one-level threshold of the main theorem. Set \(k=H2^{18}\), so \(D/k\le\tau<(33/16)D/k\) and \(\mathbb E|S_h|\le D/\tau\le k\) per head, including after rounding the hit probabilities down. Here \(D,o,M\) are for the exact physical attention weights of one head, and \(M\) denotes native value RMS. Keep Li's window coefficient \(w_i\) and sampled pool coefficient \(\max(w_i,\tau)\). Finite marks change the expectation of the latter estimator. For each light pool row put
\[
 \delta_i=w_i-\tau p'_i,\qquad
 0\le\delta_i\le\min(w_i,\tau/m).
\]
Set \(\delta_i=0\) on the window and heavy rows, including heavy equality. With \(\omega=\sum_i\delta_i/D\), the assumption \(m\ge n\) gives
\[
 \omega\le n\tau/(mD)\le\tau/D<33/(16H2^{18}).
\]
For the finite-grid HT sums \(\widehat D,\widehat N\), let \(Y=\widehat N-o\widehat D\). Their biases satisfy
\[
 \mathbb E\widehat D=(1-\omega)D,\qquad
 \|\mathbb E Y\|_2
 =\Big\|\sum_i\delta_i(v_i-o)\Big\|_2\le\sqrt{\omega}\,DM.
\]
The last inequality uses \(\sum\delta_i^2/w_i\le\sum\delta_i\) and \(\sum w_i\|v_i-o\|^2\le DM^2\). Since \(\tau^2p'_i(1-p'_i)\le\tau w_i\), independence across rows yields \(\operatorname{Var}\widehat D\le\tau D\) and \(\mathbb E\|Y-\mathbb EY\|^2\le\tau DM^2\).

For \(M>0\), apply Chebyshev at \(D/4\) and the squared-norm Markov inequality at \(DM/75\) about these expectations. The failure probability for the entire group is bounded by
\[
 H(16+75^2)\frac{33}{16k}=\frac{186153}{4194304}<0.045 .
\]
On the good event \(\widehat D\ge(3/4-\omega)D\) and \(\|Y\|\le(1/75+\sqrt\omega)DM\). Use the [reviewed dyadic coefficient and FP32 issuer](../scope/one-level.md#issuing-finite-words). Its per-tape denominator loss is at most \(\zeta^2D\) and its numerator loss at most \(\zeta DM\), where \(\zeta=2^{-10}\). Those inequalities hold for every subset. With \(\|o\|\le M\), the finite ratio error is at most
\[
 rM,\qquad r=\frac{1/75+\sqrt\omega+\zeta+\zeta^2}{3/4-\omega-\zeta^2}.
\]
Final nearest-even rounding gives \(\|x-o\|_2\le(2r+2^{-17/2})M<0.049M\). For example \(\sqrt\omega<1/350\) and \(2^{-17/2}<1/350\) give the final strict inequality by rational arithmetic. At \(M=0\) every original value is zero and every tape emits zero, including the zero-denominator branch. Thus the 5% RMS / 5% per-call target survives for this paid one-level issuer for every \(2^B\ge n\). The empirical stopping certificate in Li's paper has its own probabilistic proof for its specified randomness.

For \(B=53\) the size condition covers \(n\le2^{53}\). This theorem assumes that the \(n-|R|\) row marks themselves are independent uniform integers. At fixed inputs, a deterministic hash parameterized only by a 64-bit seed generates at most \(2^{64}\) distinct tapes. Two independent 53-bit marks have \(2^{106}\) possible pairs. A reproduction claim about the particular seeded implementation therefore requires a different interface and accounting. [Li, Appendix B and F.4](https://arxiv.org/html/2610.24991v1#A2) · [Earlier distinction for external tapes](../scope/fixed-tape.md)

## Reproduction

The small law check compares all addressed finite tapes with an independent recursive sum over conditional integer entry intervals and stopped head schedules. Additional fixtures test comparison atoms, default-grid algebraic thresholds, floor probabilities, centered estimator bias and the final rational error constants. The continuous output proof and core rational packet are separately frozen. [Checker](check_finite.py) · [Expected output](finite-receipt.json) · [Digests](FINITE-SHA256SUMS)

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/rational-inputs/check_finite.py | diff -u artifacts/kv-cache-reuse/li-k-search/rational-inputs/finite-receipt.json -
sha256sum -c artifacts/kv-cache-reuse/li-k-search/rational-inputs/FINITE-SHA256SUMS
~~~
