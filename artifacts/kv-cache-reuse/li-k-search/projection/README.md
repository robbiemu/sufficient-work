# Certifying attention on the original cache from projected keys

A single supplied query can use a rank-one key index even when the original keys have full affine rank and their original scores increase and decrease in the stored order. The writer pays to bound the discarded key coordinates. If the resulting query-specific **residual score range** is at most \(0.02\), a reader certified to \(0.039\) times the projected attention-weighted value RMS returns an actual binary32 vector within **\(0.049393\) times the original dense RMS**. This statement permits arbitrary signed original values. The synthetic native replay compares its backing reads with direct sums over distinct projected scalar keys, a global mean, the existing exact-order reader and dense original attention. [K question](../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Native writer and readers](projection.py) · [Ledger and emitted-word checks](receipt.json)

## A sharp bound for changing scores

Use the same nonempty finite set of rows and the same value vectors \(v_i\) in both attentions. Let \(p_i=e^{s_i}/\sum_j e^{s_j}\) be the original real dense weights and \(p'_i=e^{t_i}/\sum_j e^{t_j}\) the proxy weights. Write \(o=\sum_i p_iv_i\), \(M^2=\sum_i p_i\|v_i\|_2^2\) and \(o',M'\) for the corresponding proxy quantities. Suppose

\[
  \max_i(t_i-s_i)-\min_i(t_i-s_i)\le 2\eta .
\]

An absolute error bound \(|t_i-s_i|\le\eta\) suffices. The range condition also allows an arbitrary common offset. For any emitted vector \(x\) satisfying \(\|x-o'\|_2\le cM'\),

\[
\begin{aligned}
\|o'-o\|_2&\le \sinh(\eta)\sqrt{M^2-\|o\|_2^2},\\
M'&\le e^\eta M,\\
\|x-o\|_2&\le\bigl(\sinh(\eta)+c e^\eta\bigr)M .
\end{aligned}
\]

To prove this, subtract the midpoint of the residual interval and exponentiate. The resulting positive \(r_i\) lie in \([a,b]=[e^{-\eta},e^\eta]\), and \(p'_i/p_i=r_i/m\), where \(m=\mathbb E_p r\). The nonnegativity of \((r-a)(b-r)\) gives \(\operatorname{Var}_p(r)\le(b-m)(m-a)\), the scalar Bhatia–Davis inequality. For \(a<b\), maximizing \((b-m)(m-a)/m^2\) on \([a,b]\) gives \((b-a)^2/(4ab)\) at \(m=2ab/(a+b)\). The constant case is immediate. Hence \(\sqrt{\operatorname{Var}_p(r)}/m\le\sinh\eta\). Centering \(v_i\) at \(o\) and applying Cauchy–Schwarz to \(\mathbb E_p[(r/m-1)(v-o)]\) gives the first inequality. The rowwise bound \(r/m\le b/a=e^{2\eta}\) gives the second. The triangle inequality proves the claim for the already-issued words. If \(M=0\), positivity of every real softmax weight forces every \(v_i=0\) and the proxy guarantee forces \(x=0\). [Bhatia and Davis, 2000](https://doi.org/10.1080/00029890.2000.12005203)

The first constant is sharp for real scores. Set \(R=e^{2\eta}>1\), \(p=(R,1)/(R+1)\), \(p'=(1/2,1/2)\) and \(v=(-1,R)\). The original mean is zero, \(M=\sqrt R\), the proxy mean is \((R-1)/2\), and its normalized displacement is \(\sinh\eta\). At the same witness \(M'/M=\sqrt{(R^2+1)/(2R)}>1\). A proxy error of size \(cM'\) in the direction of that displacement disproves the universal replacement of \(c e^\eta\) by \(c\). The separate factor \(e^\eta\) for \(M'/M\) can be approached by giving only a vanishingly rare original row a nonzero value and the largest likelihood multiplier. The sum of the two bounds is a sufficient guarantee. Its joint optimality for \(c>0\) remains open in this derivation.

For example, the proposed joint bound \(c\cosh\eta+\sqrt{1+c^2}\sinh\eta\) also fails in general. In the witness with \(R=4\), take \(c=39/1000\) and the representable binary32 output \(x=103/64\). Then \((x-3/2)^2\le c^2(17/2)\), but \(x/M=103/128>5c/4+(3/4)(1+c^2/2)\), an upper bound on the proposed constant. These exact examples concern real logits. The native control with keys \(0,-e_2/8\), query \(e_2\), and only the second value nonzero independently shows \(M'^2=1/2>M^2=1/(1+\exp(1/(8\sqrt{128})))\) inside the \(0.01\) gate. [Rational and native checks](check_projection.py)

## Buying the range

For a fixed original key coordinate \(j\), the prototype keeps \(t_i=q_j k_{ij}/\sqrt d\), with the original head dimension \(d=128\) in the denominator. The writer records the minimum \(\ell_h\) and maximum \(u_h\) of every original coordinate over the entire published prefix. The reader purchases these endpoints. It can use the following deterministic upper bounds on the respective score *ranges*

\[
 W_{\mathrm{res}}=\frac{\sum_{h\ne j}|q_h|(u_h-\ell_h)}{\sqrt d},
 \qquad W_{\mathrm{full}}=\frac{\sum_h |q_h|(u_h-\ell_h)}{\sqrt d}.
\]

The same proof applies when the writer has paid for exact or outward residual boxes for a chosen affine approximation \(k_i\simeq A z_i+b\). It must store the factor or specify it as part of the protocol, store or otherwise purchase each needed proxy coordinate, and certify the residual of the represented proxy. A common \(b\) cancels. A paid bound \(\|k_i-Az_i-b-a\|_2\le h\) around one common center likewise gives a half-range bound \(h\|q\|_2/\sqrt d\). If different roots store different centers, compare the smallest and largest possible residual scores **across all roots** or incorporate their offsets in the proxy scores. At three rows with residual coordinates \((-1,-1,1)\), roots of sizes two and one both have local width zero. At \(q=32e_2\) and values \((-1,-1,1)\), ignoring their different shifts gives \(-1/3\) and normalized error above \(1.3\).

The experimental projection coordinate is chosen before the inputs and queries. A general learned projection would also pay the cost of constructing and validating its represented factors. This experiment measures one retained coordinate. In the native layout \(n<2^{32}\), keys and values use finite BF16 and query coordinates are supplied as exact integers \(Q_h\) in units \(U^{-1}=2^{-133}\). The four evaluation queries are native BF16. For raw dot-range numerator \(L\) and a rational half-range cutoff \(a/b\), the implementation tests

\[
             (bL)^2\le128(2aU^2)^2 .
\]

There is no floating-point gate decision. The same argument accommodates larger integer operands with their actual storage widths, source offsets and arithmetic costs. No growing-width key format is implemented in this panel.

## What each paid reader returns

The common writer stores \(n\), the selected axis, the original extrema, the already rounded uniform mean, and an exact signed total for subsequent appends. The header and extrema take 640 aligned bytes. The rounded mean takes another 512. All three new readers first test \(W_{\mathrm{full}}/2\le3/64\). If it holds they purchase that mean. The original real scores can vary across rows even in this branch.

* **Adaptive projection.** Test \(W_{\mathrm{res}}/2\le1/100\). After a pass, apply the reviewed signed-prefix reader to the sorted scalar keys, original row IDs and original values. The physical scalar copy is two bytes per row in chronological order. A purchased ID selects the corresponding scalar or the original value, and virtual zeros fill the other 127 coordinates of a key in working memory. The index contains the full rank-to-original permutation, a shared monotonicity header, signed value checkpoints and their field widths. Each maximum and interval endpoint comes from purchased data. Let \(c=39/1000\) for the actual emitted proxy words. At \(\eta=1/100\), \(\sinh\eta+c e^\eta<0.049393\). [Proxy theorem and rounding](../alternatives/prefix.md) · [Independent review of the reused reader](../review/monotone/review.md)
* **Direct sums by scalar.** Test \(W_{\mathrm{res}}/2\le3/64\). Each binary root stores a sorted entry per distinct scalar word, its multiplicity and a packed, exact signed vector sum of the corresponding original values. Purchase the maximizing scalar from each root, then purchase individual entries and sums in descending order. The direct reader uses each retained scalar's own individually evaluated coefficient. It stops a root when the current coefficient is zero. It buys no original K/V on this branch. This comparator exploits ties and can spend fewer backing lines than a sparse checkpoint reader.
* **Global mean.** A failed whole-score range test takes the original dense fallback. The adaptive and scalar-group readers also take that same fallback when their projection test fails. Each charges the original full K/V and all previously purchased metadata. The dense reader uses the paid original maximum, directed exponential coefficients and actual FP32 emission. The error reference throughout is exact real dense attention on the original rows.

For the direct scalar reader, let \(w_i=\exp(t_i-\max t)\), \(D=\sum_i w_i\), and \(p=\operatorname{bitlength}(n)+32\). The certified integer coefficient divided by \(2^p\) is a lower approximation within \(2^{1-p}\) of \(w_i\). When a sorted root stops, its first omitted weight and every later weight are at most \(2^{1-p}\). Thus the assigned \(s_i\) satisfy \(0\le s_i\le w_i\), \(\sum(w_i-s_i)\le\epsilon D\) for \(\epsilon=2^{-31}\), and \(S=\sum s_i>0\). Since \((w_i-s_i)^2/w_i\le w_i-s_i\), weighted Cauchy–Schwarz centered at \(o'\) bounds the exact rational candidate's error by \(\sqrt\epsilon\,M'/(1-\epsilon)\).

The candidate uses row probabilities at most \(p'_i/(1-\epsilon)\). With \(E_h=\sum_i p'_i v_{ih}^2\), its coordinate \(y_h\) satisfies \(y_h^2\le E_h/(1-\epsilon)\) and \(|y_h|\le 2^{133}E_h/(1-\epsilon)\), using the minimum nonzero BF16 magnitude. In the subnormal range the squared distance to nearest binary32 is at most \(2^{-150}|y_h|\). In the normal range the squared relative error is at most \(2^{-48}\). Summing yields a rounding allowance \(2^{-17/2}M'/\sqrt{1-\epsilon}\). It follows that \(c=7/2500=0.0028\) suffices for the direct scalar reader. The stored uniform mean has the same rounding argument with \(\epsilon=0\). Both therefore have original-radius factor below \(0.049827\) at \(3/64\). Exact rational checks can use \(\sinh h\le h/(1-h^2)\) and \(e^h\le1/(1-h)\) on \(0\le h<1\) to certify both \(0.05\) cutoffs. [Directed coefficients and emission](../../rolling-pilots/length-scaled-regions/dyadic/issuer-proof.md)

For a fixed tolerance, the adaptive reader buys \(O(\log^2(n+1))\) rank intervals at fixed dimension and \(O(g)\) additional value rows per interval for checkpoint spacing \(g\). Its work and aligned reads on a pass are polynomial in \(b+\log(n+1)\) when \(g\) is polylogarithmic and the maximum operand bit width is \(b\). Its resident index additionally pays for the scalar copy, the row ID per rank and \(O((n/g+\log(n+1))d(261+\log(n+1)))\) bits for signed checkpoints. Reading every distinct scalar can be linear in the number of populated scalar groups across roots. There are at most 65,279 numerically distinct finite native BF16 scalar values per root. For arbitrary wider scalar keys that alphabet bound changes.

## Original-input comparisons

The fixture gives one key coordinate a BF16 discretization of \([-4,4]\). In 127 other coordinates the random rows independently take signs of \(2^{-11}\). A zero row, 127 sparse residual rows and one primary-axis row give 129 explicit affinely independent rows. A seeded permutation puts rows in chronological storage. The values have signed coordinates, a leading coordinate correlated with the primary key and occasional large coordinates. Four queries use fixed leading magnitudes \(1/32,8,128,-64\), with independent signs of magnitude one in the remaining coordinates. Full rank follows from the explicit basis and is checked again after permutation.

For every choice of these 127 query signs and every leading magnitude, the residual half-range is bounded by \(127\,2^{-11}/\sqrt{128}<0.005482\). The diffuse head passes the global-mean test. All three other heads pass the projection and fail the global-mean test. For each of the twelve fixed head/size pairs the observer also records two original-ID pairs exhibiting a strict increase and a strict decrease of the original dots in each of the old sum-sorted order and the scalar-sorted order. Requiring exact monotonicity would lose these examples. On an additional 512 random signs per size, with leading magnitude 8, 64 or 128, the old paid gate and global-mean gate had zero passes while the projection gate had 512. These frequencies describe the specified synthetic sign distribution.

Both original and projected comparisons use the same original value bytes. The cold 128-byte line meter permits sharing between the four queries of one call. All rows bought to reconstruct sparse checkpoints and the replicated scalar/permutation lines are in its bill. The observer purchases the original input after the output is frozen. It independently decodes BF16, encloses real exponential weights and tests the represented FP32 words. Its output hashes agree between checkpoint spacings. Each call additionally receives 1,024 B of native queries and emits 2,048 B of output. The measurements describe backing-address traffic. Working memory, allocator overhead, wall-clock time, hardware transactions and real-model acceptance are outside the measurements. [Complete per-head, per-object bills and dense enclosures](receipt.json)

| Rows | Projected adaptive reads, \(g=1\) | Projected adaptive reads, \(g=64\) | Direct scalar-group reads | Mean and fallback reads | Exact order and fallback reads | Dense original reads |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 72,064 B | 295,296 B | 174,848 B | 2,098,304 B | 2,097,792 B | 2,097,152 B |
| 16,384 | 111,104 B | 424,064 B | 248,320 B | 8,389,760 B | 8,389,248 B | 8,388,608 B |
| 65,536 | 147,200 B | 291,200 B | 317,056 B | 33,555,584 B | 33,555,072 B | 33,554,432 B |

| Rows | Adaptive index, \(g=1\) | Adaptive index, \(g=64\) | Scalar-group index | Mean index | Exact-order index | Distinct projected scalars |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 628,992 B | 36,096 B | 175,232 B | 1,536 B | 26,368 B | 1,265 |
| 16,384 | 3,705,088 B | 155,136 B | 248,704 B | 1,536 B | 120,064 B | 1,789 |
| 65,536 | 17,303,808 B | 658,688 B | 317,440 B | 1,536 B | 526,080 B | 2,304 |

At 65,536 rows, the \(g=64\) adaptive group pays 172,544 B for original values, 34,560 B for copied scalars, 24,832 B for original row IDs, 57,344 B for signed checkpoints and 1,920 B for the remaining metadata and the diffuse mean. Its index includes the *entire* 131,072 B scalar copy, 262,144 B permutation and 263,168 B signed checkpoint payload. Each of its three non-diffuse heads closes 71–105 intervals. Direct scalar grouping uses fewer query bytes than \(g=64\) at the two smaller sizes. At the largest size \(g=64\) saves 25,856 query bytes relative to grouping and uses 341,248 more resident index bytes. Checkpointing every rank is the lowest-traffic tested method at all three sizes and has the largest resident index.

The same \(g=64\) reader can purchase two bytes of an original key whenever it needs its scalar. This layout omits the entire replicated scalar stream and charges every touched original 128 B line. For the three increasing sizes it reads 335,232 B, 456,704 B and 313,728 B, with resident indices of 27,904 B, 122,368 B and 527,616 B. At 65,536 it pays 57,088 B for original key lines. The full-word outputs match the copied-scalar layout in every case.

Across the nine non-diffuse head/size pairs the largest independent upper bounds on actual error divided by original RMS are \(0.001015\) for adaptive and \(0.0000361\) for direct scalar sums. The diffuse global means are below \(0.003113\). An independent original-value norm cap, an audited dense output word and the reverse triangle inequality give lower bounds **above \(0.05147\)** on the global mean's true normalized error for all nine non-diffuse cases. Thus its fallbacks matter even if its geometric test could be tightened. The 65,536-row concentrated head spans about 90.33 original score units.

## Append work and failures

The large-panel writer reads the incoming K/V, writes retained original K/V, reads every displayed original row during its seal, sorts, forms exact signed sums and writes the complete padded index. Its directory is priced both when reserved and when populated. Separate package bills let each method retain only its own data. The uniform-mean state includes the exact signed total and its widths for later appends, even though the reader does not purchase that total.

The incremental test builds immutable suffix roots at stable addresses. On append number \(m\) it seals only the last \(m\mathbin{\&}(-m)\) original rows, retires superseded root references and publishes the remaining old roots plus the new root. It reads and rewrites the exact global sum and extrema, computes the rounded mean, and prices read-modify-write of a partially filled scalar line. One original row participates in at most \(1+\lfloor\log_2 n\rfloor\) such seals. Sorting and exact fixed-dimensional arithmetic therefore give amortized polynomial work in operand widths and \(\log(n+1)\) per append. A full carry can read the entire source.

Through 259 actual appends, the test reads 657,408 B of original source during seals, writes 608,640 B of index material in total, and reads and writes another 132,608 B each to ingest and retain original K/V. The largest single seal reads 131,072 B. The final live index occupies 5,504 B across roots of sizes 256, 2 and 1 and the shared state. The unreclaimed test arena additionally retains 101,632 B of retired root payload. Thus this allocation holds 107,136 B of live and retired index payload at the end. A production allocator could reclaim retired objects after outstanding readers release them. The live bound applies to one current snapshot. All four final outputs and branch decisions agree with a separate seal from the same original rows. [Incremental implementation](history.py) · [Previous-state reads, all writes and exact final agreement](receipt.json)

A two-row native rejection uses equal proxy scalars, discarded coordinates \(-1,1\), query \(32e_2\) and values \(-1,1\). The omitted term would turn the projected mean zero into original normalized error \(\tanh(32/\sqrt{128})>0.99\). The gate buys 640 B of metadata and falls back to the 1,024 B original source. Conversely, the 705-bit query control has a large constant discarded score, zero discarded range and a nontrivial proxy read along stored axis 37. A 257-row fixture with four times stronger residual-query coordinates has certified half-range \(0.021925\) or less. The adaptive gate rejects and the direct group gate passes. Further controls cover zero original RMS and opposite signed subnormal output words.

## Relation to prior work

Gupta, Huang, Saha, Xu and Ye already reduce exact low-rank queries or keys to lower-dimensional attention and analyze the one-dimensional case. Wang, Han, Xu and Srivastava target projected query–key residuals in SQuat's compression objective. Lesens, Rakhshan and Rabusseau analyze low-rank attention factorization and propagate approximation errors through softmax and the value/output matrices. Wang, Brunswic and Sengupta use projection residuals to reason about reranking and report that a separate page search certified to omit at most 10% of attention mass still read at least 99.7% of far keys on average in their test. The repository also uses centered residual score ranges for query-anchor reuse under a maximum-row-norm metric. [Gupta et al., Theorem 1.4 and Section 3.1](https://arxiv.org/html/2505.14840v1) · [SQuat, Section 3.1](https://arxiv.org/html/2503.24358v1#S3.SS1) · [KQ-SVD, Appendix A](https://arxiv.org/html/2512.05916v1#A1) · [Wang, Brunswic and Sengupta, Sections 4.2 and 7](https://arxiv.org/html/2612.13325v1) · [Earlier query-anchor record](../../../../records/682f3bfb-686a-4755-a733-1565250c7e5a.md)

The certificate here combines a bought query-specific residual range, a reader for the represented proxy, actual FP32 return words, and normalization by the *original* weighted RMS of unchanged values. It issues a deterministic attention vector. Li's sampled row addresses and stopping transcript require additional information. A question for a captured prefix is how often a fixed or causally chosen projection certifies incoming queries after its factor storage, all failed tests and its original-source fallback are charged.

## Observer corrections from independent review

The original observer inherited a 0.039 assertion from the proxy reader. A
native two-row example with keys ±e₁/2, values ±e₁ and query e₁ legitimately
returns zero with original normalized error about 0.044166. The revised
[observer](observer.py) checks original outputs at 0.05 and proxy outputs at
0.039. The earlier stricter check did not invalidate the published panel
bounds, but it would reject valid future outputs. A second two-row control
uses integer queries of 951 and 1,301 bits: score-span reporting now scales
with decimal arithmetic before conversion and emits a scientific string when
the final span exceeds binary64. Both failures were independently reproduced
before correction. The former observer and receipt are preserved by the
[independent reviewer](../review/projection/).

## Reproduction

Run from repository base `e0c0c0d72ff12721ba72744eae3bac4cd69611b0` plus the frozen artifacts, with CPython 3.12.16 and NumPy 2.3.5. The imported alternatives manifest has SHA-256 `1c5ab0ce6939708c0de786b94e5265304377c6947735cea030e86feda830a71c`.

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/projection
T=$(mktemp -d)
(cd "$P/../alternatives" && sha256sum -c SHA256SUMS)
OPENBLAS_NUM_THREADS=1 python -B "$P/check_projection.py" --output "$T/receipt.json"
cmp "$T/receipt.json" "$P/receipt.json"
(cd "$P" && sha256sum -c SHA256SUMS)
~~~
