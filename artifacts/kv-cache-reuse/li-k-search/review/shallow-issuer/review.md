# Independent review of the relative-count attention issuer

**Verdict.** I support the corrected deterministic FP32 issuer and its paid normalization for the sampled issuer. For a nonempty prefix of rational 128-dimensional keys, any rational queries, fixed head count, finite BF16 values and fixed rational \(63/64<\beta<1\), every published index gives \(\|x_h-o_h\|_2<0.019M_h\) on every positive-RMS head. A zero-RMS head emits positive zero in every coordinate. The error uses the physical softmax weights. Query work and aligned 128-byte accesses each obey the stated worst-case bound. Construction is randomized with the stated fixed-history expected cost. Each realized index answers deterministically and its guarantee is uniform over future queries, including queries chosen from earlier answers. [Corrected issuer](../../shallow-sampling/relative-issuer.md) · [Geometric premise and its independent review](../shallow-lemma/review.md) · [Frozen inputs](inputs.sha256)

The initial checkout was `8041e3267a4352d29f4dd9a96d3e5b91b3a88347`. The original statement had SHA-256 `6e3e10b84d56685907765532353c069363b526b92d676086fd3cccbfa755f453`. I found a signed-zero mismatch in its implementation link and the root separately reproduced it. The corrected statement has SHA-256 `95c5c4337a596aed49a2e7b771ef4b17f1f96f1004acffdae455c13449b8b399` and its manifest has SHA-256 `fd03606324c3189f42afc0d0fa85455f7c2ba2843f4ae6865b1a1d3384d2a2f9`. Both author receipts reproduce. I compared the archive to the four original input digests supplied before the review. [Original packet](../../shallow-sampling/archive/initial-issuer/relative-issuer.md) · [Correction and independent reproduction](../../shallow-sampling/signed-zero-correction.md)

## From relative counts to positive mass

The geometric discrepancy proof divides the error into mixed-group mass and quota rounding. For any fixed \(\eta\le1/2\), increase the ordinary depth until the first term is at most \(\delta/2\), then take a sufficiently large multiple \(L\) of \(r\) to bound quota rounding by \(\delta/2\), with \(\delta=\eta/(2r)\). These effective choices depend on the trial \(r\) and fixed dimension. The shallow partition theorem bounds crossings independently of \(L\) for \(r<L\) dividing \(L\). The finite compiler search therefore still terminates for \(\beta>63/64\). The stronger discrepancy preserves the Hall allocation. Original row IDs lift repeated physical keys to distinct points in dimension 129, leaving \(\lfloor129/2\rfloor=64\). Physical queries assign coefficient zero to the ID. [Geometric construction](../../shallow-sampling/geometry.md) · [Matoušek, Theorem 3.1](https://doi.org/10.1016/0925-7721(92)90006-E)

In the dense branch \(s>L/r\), the actual count satisfies \(N>(1/r-\delta)m\). Thus the absolute error of \(ms/L\) is at most \(\delta m\), less than \(\eta N/(2-\eta)\). At \(s=L/r\), sparse recursion still covers every boundary row. The accepted and terminal children partition the qualifying rows, so their signed count errors add in absolute value to at most \(\eta N\). In particular empty and fully qualifying nodes answer exactly. This proof holds simultaneously for every closed rational cut of every published bucket. [Closed-cut and witness rules](../../shallow-sampling/geometry.md#returning-spans-and-a-true-witness)

For \(B=b_K+b_Q\), the product of all 128 coordinate-pair denominators is at most \(2^{128B}\). Distinct dot values are consequently separated by at least \(2^{-256B}\), and every absolute dot is below \(128\cdot2^B\). Paid closed-emptiness bisection narrows the feasible lower endpoint to less than that gap from the global maximum. Any true qualifying witness then attains the maximum, even if several rows tie. Its source dot can be reconstructed exactly. Using this same maximum for all value groups avoids a group-dependent factor in their masses. [Rational gap search](../../shallow-sampling/proof.md#one-paid-maximum-and-a-dyadic-envelope)

For decreasing true coefficients \(c_j=\exp(-jh/\sqrt{128})\), every valid earlier lower approximation at index \(k\le j\) is at least \(c_j-2u\). Taking the minimum through \(j\) therefore keeps \(c_j-2u\le g_j\le c_j\). The differences \(g_j-g_{j+1}\) are nonnegative. Applying the relative count interval term by term gives a relative estimate of each *step-weighted* bucket mass, including a zero mass. Within a bin, moving to its right deficit endpoint loses less than \((h/\sqrt{128})w_i< w_i/256\). Rows past the last cut have \(w_i<e^{-p}<u\). For the original mass \(D\ge1\), it follows that \(\lambda=2nu/D<2^{-31}\).

There is a genuine monotonicity failure even in a single certified local tree. Take \(m=12{,}291\) collinear lifted rows in order, omit the first three from the \(L=12{,}288\) sample, and use four consecutive raw children receiving the sample quartiles. The total-variation discrepancy on **every** subset is \(3/m=1/4097<1/4096=\eta/(2r)\) at \(r=4,\eta=1/512\). At the prefix of 3,075 rows the sample has \(L/r\) hits and the sparse branch returns 3,075. The next prefix has 3,076 rows and the dense estimate becomes \(12590081/4096\). The apparent bin count is \(-5119/4096\). Across all 23,552 coefficients the nonnegative weighted sum still meets its relative guarantee. Its value equals the exact telescoped sum of the signed estimated bins. A fixed tree gives identical estimates to identical row incidences, since a partial child must recurse in either sparse traversal and pure children are exact. The author's equal-true-count example allows independent estimates at the two cuts. The local tree here instead changes one actual row. [Independent checker and receipt](receipt.json)

## Original weighted RMS and actual words

Let \(E_t=\sum_i w_i v_{it}^2/D\) for the original weights. Within coordinate \(t\), the word buckets are disjoint, giving

\[
  |\widehat N_t-\widetilde N_t|
    \le \eta\sum_i \widetilde w_i |v_{it}|
    \le \eta D\sqrt{E_t}.
\]

Sum the squares over coordinates to get \(\eta DM\) for the vector norm. Opposite signs and near-total cancellation are permitted. Write \(w_i-\widetilde w_i=r_i+s_i\) with \(r_i\le\alpha w_i\) and \(0\le s_i\le\min(w_i,2u)\), \(\alpha=1/256\). Then \(\sum r_i^2/w_i\le\alpha^2D\) and \(\sum s_i^2/w_i\le2nu\). Centered weighted Cauchy–Schwarz, using \(\sum w_i\|v_i-o\|^2=D(M^2-\|o\|^2)\), bounds the step numerator's centered error by \((\alpha+\sqrt\lambda)DM\). The all-row denominator error contributes at most \(\eta D\|o\|\). Dividing by the positive lower bound \(cD\), where \(c=(1-\eta)(1-\alpha-2^{-31})\), gives the stated pre-round ratio.

One finite example explains the square root. With \(n=4095\), \(p=44\), put a zero-valued maximizer above 4,094 equal rows carrying the largest-magnitude negative BF16 value. The checker's valid downward coefficient first vanishes at \(j=10841\) inside the retained grid. At this deficit \(jh\), the positive physical weight lies in \((u,2u)\). The aggregate issues zero even with exact counts. Its squared error divided by \(M^2\) equals the true attention fraction \((n-1)w/(1+(n-1)w)\), which exceeds \(3\cdot2^{-31}/4\). The relative norm error lies strictly between 20 and 21 parts per million. The affected values can all be very large while their total attention fraction is small. [Independent fixture](check.py) · [Numerical receipt](receipt.json)

Clamping the rational coordinates to the finite BF16 box contracts their Euclidean distance to \(o\). For a real coordinate in the FP32 subnormal range, the rounding error is at most both \(|o_t|\) and \(2^{-150}\). The spacing of nonzero BF16 values from zero gives \(2^{-133}|o_t|\le E_t\), so the squared rounding error is at most \(2^{-17}E_t\). In the normal range, the relative bound \(2^{-24}\) suffices. Comparing the rounded clamped vector to a nearest word vector for \(o\) gives the final upper factor

\[
  \frac{2(\alpha+\sqrt{2^{-31}}+2\eta)}{c}+2^{-17/2}
       < 0.018523 < 0.019 .
\]

For example, squaring gives \(\sqrt{2^{-31}}<21580/10^9\) and \(2^{-17/2}<2762136/10^9\), which imply the first strict upper bound by rational arithmetic. The FP32 conversion searches the magnitude and chooses the even endpoint at a midpoint. The BF16 box lies inside the finite FP32 range. An exactly zero rational yields positive zero. An inexact negative input rounding to zero retains its sign under IEEE 754. In the flat example with one negative minimum subnormal and \(2^{17}\) or \(2^{18}\) rows, every cut contains every row. All estimates are exact and the common \(g_1\) cancels, giving \(-2^{-150}\) or \(-2^{-151}\). Both are issued as `0x80000000` by the corrected reference. The initial link's helper emits `0x00000000` under its explicit canonical-zero contract. The real-valued certificate holds with either word. Positive original weights force every value coordinate to vanish at \(M=0\). [IEEE 754-2019, §§4.3 and 6.3](https://doi.org/10.1109/IEEESTD.2019.8766229) · [RISC-V BF16 format and subnormals](https://github.com/riscv/riscv-bfloat16/blob/main/doc/riscv-bfloat16-format.adoc) · [Corrected word converter](../../shallow-sampling/check_issuer.py)

## Normalization, space and paid query work

The unrounded all-row mass satisfies \(cD<\widehat D\le(1+\eta)D\). Hence \(U=\widehat D/c\) obeys \(D\le U<(33/32)D\). With \(k=H2^{18}\), the least power of two exceeding or equal to \(U/k\) obeys \(D/k\le\tau<(33/16)D/k\), including exact dyadic boundaries and negative exponents. Pre-mark computation fixes \(\tau\) independently of this call's marks, conditional on the published tree, query and past. On each head, the expected number of true pool hits is at most \(D/\tau\le k\) under the continuous law, and flooring individual probabilities preserves this upper bound for finite IID marks. The threshold interval is exactly the one used by the earlier one-level variance, finite bias and rounding proofs. Their stochastic output guarantee and cost retain their original assumptions, including the window charge and the finite-grid size when applicable. The deterministic issuer itself builds no marks. [One-level moments](../../scope/one-level.md) · [Finite IID bias and budget](../../rational-inputs/finite-marks.md#biased-finite-grid-ht-and-the-native-certificate) · [Shared-hit and stopping theorem](../../shallow-sampling/proof.md)

Within a chronological block, the all-row population and the 128 observed-word partitions total \(129m\) logical row memberships. The fixed number of samples and pointers per occupied node adds a constant storage factor. Each group uses local slots and stores its original IDs, so a small group needs space proportional to its own size. Directories have at most one entry per membership. Conditional on each fixed group, finite fresh auxiliary builds have their near-linear expected cost. Summing over coordinate partitions and binary carries gives \(O(n\,\mathrm{poly}(b_K+\log(n+1)))\) total writer bit work and backing accesses. The current published size beyond retained inputs is \(O(n(b_K+\log(n+1)))\) bits. The initial grouping scan is only one part of the charged build.

If \(F\le2^{16}\) is the alphabet bound, concavity gives \(\sum_z m_z^\beta\le F^{1-\beta}m^\beta\). Nonempty directory reads are covered because \(m_z^\beta\ge1\). Summing over binary block sizes costs \(O(n^\beta)\) per coordinate and cut. The common sample size \(L\) is fixed for all groups. With \(Q=L2^p\), write \(\widehat D=A/Q\) and \(\widehat N_t=B_t/(Q2^{133})\). Here \(A>0\), \(A\le(1+\eta)nQ\), and \(|B_t|\le(1+\eta)nQ\,2^{133}V_{\max}\). Each unreduced output is \(B_t/(2^{133}A)\). Thus even severe cancellation and unrelated rational key denominators leave the final arithmetic at \(O(\log L+p+\log(n+1)+261)\) bits. Raw rational comparisons, \(O(\log(n+1))\) cuts, accumulation, rounding and the aligned lines for all fetched fields then fit the query bound. For widths growing faster than polylogarithmically, the displayed width polynomial must be retained.

## Prior results and scope

Aronov and Sharir already give the relative halfspace-count target, shallow recursion with a local deep estimate, and the exponent \(1-1/\lfloor d/2\rfloor\) up to slowly growing factors. Their paper discusses both random samples and deterministic alternatives, and gives near-linear preprocessing for some parameter choices. Phillips and Zheng's Corollary 4.5 also relates smooth range averages to binary superlevel sets for additive sample approximation. Gupta, Huang, Saha, Xu and Ye's Lemma A.4 constructs reusable signed monomial-weighted halfspace sums for fixed-dimensional attention. Huang and Chen give a rational bit-complexity batch attention theorem and a planar static online structure. The reviewed result combines simultaneous checked count accuracy, the growing-width append and aligned-line model, finite-word buckets and an original-weighted-RMS FP32 guarantee. These comparisons support the scope of the composition. They do not establish priority for its ingredients. [Aronov and Sharir, §§2–3, Algorithm 1](https://www.cs.tau.ac.il/~michas/apx-siam-final.pdf) · [Phillips and Zheng, Corollary 4.5](https://arxiv.org/abs/1510.09123) · [Gupta et al., §3 and Lemma A.4](https://openreview.net/pdf/d73280d70fda57593541faaba8a0e1a988526b4e.pdf) · [Huang and Chen, Theorem 1.1 and Corollary 4.6](https://arxiv.org/abs/2611.06055)

This is a theoretical original-input output certificate in the charged model of K. Constants include the fixed geometry compiler and value format. The executable checks cover a certified local geometry and finite arithmetic fixtures. The full compiler was not executed. K3's disjoint unopened-mass accounting and pinned decoder p95 comparison remain separate empirical and interface requirements. [K criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [K3 criterion](../../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

## Reproduction

The independent checker uses Python 3.12.16 and its standard library. Its 224-bit directed fixed-point recurrences use a reciprocal positive Taylor series for the physical weights. It checks every coefficient of the local-tree example, including 638 increases before running-minimum repair. The 128-coordinate fixtures include rational scores differing from a bin boundary by \(1/(2^{311}+19)\), cancellation, a second query chosen by the first word, and a perturbation of relative counters causing all 128 coordinates to clamp. Adversarial counter errors in the vector fixtures exercise the inequalities over all locally admissible outputs. The separate raw-child tree uses one fixed sample for every tested cut. The independent converter uses exponent selection and integer significand rounding. It matches the revised routine on all 65,280 finite BF16 words, on 6,126 signed quarter- and midpoint cases, and on four rational perturbations too fine for binary64. [Checker](check.py) · [Expected output](receipt.json)

Run from the repository root with assertions enabled.

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/review/shallow-issuer/check.py | diff -u artifacts/kv-cache-reuse/li-k-search/review/shallow-issuer/receipt.json -
python3 -B artifacts/kv-cache-reuse/li-k-search/shallow-sampling/check_issuer.py | diff -u artifacts/kv-cache-reuse/li-k-search/shallow-sampling/issuer-receipt.json -
python3 -B artifacts/kv-cache-reuse/li-k-search/shallow-sampling/archive/initial-issuer/check_issuer.py | diff -u artifacts/kv-cache-reuse/li-k-search/shallow-sampling/archive/initial-issuer/issuer-receipt.json -
sha256sum -c artifacts/kv-cache-reuse/li-k-search/review/shallow-issuer/inputs.sha256
sha256sum -c artifacts/kv-cache-reuse/li-k-search/shallow-sampling/ISSUER-SHA256SUMS
sha256sum -c artifacts/kv-cache-reuse/li-k-search/review/shallow-issuer/SHA256SUMS
~~~

The original link discrepancy can also be replayed directly against the legacy module, whose imports use NumPy. I ran this check with NumPy 2.3.5.

~~~sh
python3 -B - <<'PY'
import runpy, struct, sys
from fractions import Fraction
sys.path.insert(0, "artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic")
from terminal import fp32_word
current = runpy.run_path("artifacts/kv-cache-reuse/li-k-search/shallow-sampling/check_issuer.py")["nearest_word"]
for p in (150, 151):
    x = Fraction(-1, 2**p)
    assert fp32_word(x.numerator, x.denominator) == 0
    assert current(x) == int.from_bytes(struct.pack(">f", float(x)), "big") == 0x80000000
PY
~~~
