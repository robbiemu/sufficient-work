# Independent review of the categorical sampler and four-head issuer

**Verdict.** The exact row law, the expected query and writer bounds, and the 18,585-draw FP32 certificate hold under the stated assumptions. For a fixed nonempty prefix and four supplied queries, the probability that any output misses 5% of its head's original weighted value RMS is at most 0.049962087. The native byte claims reproduce on the specified synthetic groups. The reviewed categorical manifest has SHA-256 `f2efdea76eb7388ab31c568e64ca4c76a9d8bfbfe55f50076d4e590d40522575` on base `e0c0c0d72ff12721ba72744eae3bac4cd69611b0`. [Reviewed statement](../../categorical/proof.md) · [Median constants](../../categorical/median.md) · [Pinned inputs](inputs.sha256)

## Sampling and finite work

For a fixed head put \(D=\sum_i w_i\), \(B=\sum_i c_i\) and \(q=2^{-J}\). The outward integer cut at each level makes its middle-band cap at most \(2e^{1/8}w_i<3w_i\). In the last band even an arbitrarily small positive weight retains cap \(q\). Thus \(D\le B\le 3D+nq<4D\) since \(D\ge1\). Exact integer tickets give each physical row probability \(c_i/B\), including duplicate keys at different addresses. Its accepted mass on a proposal is \(w_i/B\). The geometric rejection series yields \(w_i/D\) and mean proposal count \(B/D<4\). Fresh independent bits after each success give iid draws within a head, conditional on inputs fixed before the call. This permits queries selected using earlier calls.

The integer ticket count has logarithmic width. Out-of-range words cost fewer than two trials in expectation, with a zero-bit case at count one. At refinement depth \(t\), \(J+t+O(1)\) absolute precision bits for the exponential suffice after division by any cap. Testing a large deficit before exponentiation prevents work proportional to its magnitude. In the small-deficit branch the square root, bounded-argument Taylor sum and repeated directed squarings need polynomial bit work. An ambiguous uniform prefix has probability at most \(4\,2^{-t}\), uniformly in the fixed candidate. This tail pays for growing precision. A new proposal is reached based on the earlier attempts, so its expected cost can be bounded before conditioning on its own acceptance.

The reviewed partition supplies disjoint row spans in a common per-block permutation, paid exact maxima, and source identifiers. Its bound holds for every accepted index. Sorting all cut endpoints subdivides this one permutation, avoiding a Cartesian product of spans. At fixed dimension 128 and rational \(127/128<\beta<1\), this gives the stated \((n^\beta+S)\operatorname{poly}(b+\log(n+1)+\log(S+1))\) expected query bound for \(S\) draws. The partition's published-space and fixed-history expected construction bounds transfer. The native reader instead uses paid slope boxes and permits a linear preparation when a box fails. [Partition audit](../partition/review.md) · [Canonical cut audit](../canonical/review.md) · [Ordered-index audit](../monotone/review.md)

The output-only race also checks. With downward coefficient deficit \(E/D<2^{-23}\), centering at \(o\) and weighted Cauchy–Schwarz bound the dense unrounded error by \(\sqrt{E/D}\,M/(1-E/D)\). Comparing nearest words for the candidate and for \(o\) gives dense FP32 error below \(0.003453M\) when \(M>0\). At zero RMS it returns zero. A stochastic winner can fail only on a tape where the uncapped stochastic run fails. Alternating charged elementary steps bounds the total by twice that run's work up to the stated simulation overhead. This gives all-tape termination of the output interface. An exact infinite-bit categorical transcript has the usual almost-sure termination guarantee. [Native FP32 bound](../../../rolling-pilots/length-scaled-regions/paid-query/proof.md#actual-fp32-certificate)

## Independent derivation of the median bound

Let \(z\) be the coordinatewise median of \(2k-1\) signed error vectors \(e_i\). Fix an **ordered** tuple of \(k\) coordinates \((j_1,\ldots,j_k)\), allowing repetitions. For each coordinate, at least \(k\) rows have \(|e_{ij}|\ge|z_j|\). Choose distinct witnessing rows in order. There are at least \(k(k-1)\cdots1=k!\) choices because each prior choice removes at most one eligible row. Each resulting product dominates \(\prod_\ell z_{j_\ell}^2\). Sum over ordered coordinates and then group the distinct ordered row assignments into unordered sets. This proves directly

\[
k!\,\|z\|^{2k}\ \le\!
\sum_{i_1,\ldots,i_k\ {\rm distinct}}\ \prod_{\ell=1}^k\|e_{i_\ell}\|^2
= k!\sum_{|I|=k}\prod_{i\in I}\|e_i\|^2 .
\]

The argument covers ties, zero coordinates and different witness sets by coordinate. Equality is possible with \(k\) copies of a vector and \(k-1\) zero rows. It independently confirms the proof via the capped simplex. The checker enumerates all 1,000 ordered witness families for five rows and three coordinates. [Independent finite checks](check.py)

Each centered batch mean has expected squared norm at most \(aM^2\), where \(a=\sum_j\alpha_j^2\). Taking expectations of the distinct-row products uses independence of the batches. With 2,347 weights of 18 and 1,370 of 17 divided by 65,536, \(a=578179/2147483648\). The five exact batch coordinates lie in the finite BF16 magnitude box on the \(2^{-149}\) grid, and their coordinatewise median preserves both properties. Gradual-underflow binary32 represents every subnormal target on this grid exactly. For normal coordinates the componentwise relative error is at most \(u=2^{-24}\), including midpoint ties. Writing \(r=(1/20-u)/(1+u)\), the exact median error threshold \(rM\) leaves room for final rounding. Markov on the sixth power and a four-head union bound give \(40a^3/r^6=0.049962086980\ldots\). At equal size 3,716 the same bound gives \(0.050001760968\ldots\). These are sufficient-inequality thresholds. The one-batch 32,768-draw certificate follows from the ordinary second moment. Both issuers return exact zero when \(M=0\). [Exact constants and edge outputs](receipt.json)

Independence between batches matters. Take 59,472 flat-score rows, one of value \(e_1\), and copy one iid batch of 3,717 draws into all five batches. The individual batch distributions still match the construction. On any hit the output is at least \(17/65536\), while the true mean is \(e_1/59472\) and the 5% tolerance is \(1/(20\sqrt{59472})\). These weighted averages are exactly representable. The first two inclusion–exclusion terms give a **single-head** failure probability of at least \(28807/475776>0.06054\). Independence across different heads is unnecessary for the union bound.

For a one-row prefix, both the zero-query and ranked paths produced the original BF16 values as FP32 under both issuers, including extrema, signed least BF16 values and canonical zero. An eight-row uniform fixture supplies an explicit 55,755-bit tape through the ordinary packed reader. Opposite BF16 extrema cancel exactly, an 18-versus-17 contribution produces each sign of the least FP32 subnormal, and the same run resolves both normal halfway parities at each sign. In a two-row fixture, a rare value of positive energy has weight \(e^{-128\sqrt2}\). The seeded mean run rejected 8,009 proposals of that row. A zero output then has relative error \(\sqrt{w/(1+w)}\), which the proof covers despite the arbitrarily small RMS allowed by the model. The corresponding all-zero-energy case also emits zero. [Native tapes and construction](check.py)

## Native reads, entropy and publication

Both original checker commands reproduced their receipts byte for byte. I ran the packed reader again with byte stores that expose only bounded reads and count the touched 128-byte lines independently. From original source words, the second checker reconstructed the rank orders, gate orientations, score deficits and caps. It enumerated 1,048,835 memberships and checked all 716,859 actual proposal tickets and acceptance decisions. It rebuilt the seeded bitstreams, including 240,210 discarded out-of-range words, and verified entropy consumption at both issuer cutoffs. For each accept or reject, directed logarithm bounds compared the integer score deficit with the uniform interval endpoint. Independent exact signed fixture sums and IEEE casts reproduced all emitted word vectors. The largest upper RMS error ratio in the original directed observer was 0.010285945205. [Independent meter](meter.py) · [Meter receipt](meter-receipt.json) · [Frozen source observer](../../categorical/replay.py)

| Native fixture and median issuer | Source and index | Entropy | Combined | Signed prefix | Dense K/V |
| --- | ---: | ---: | ---: | ---: | ---: |
| 65,536 rows, mixed | 16,854,656 B | 621,568 B | 17,476,224 B | 438,912 B | 33,554,432 B |
| 65,536 rows, concentrated | 2,087,040 B | 516,864 B | 2,603,904 B | 138,880 B | 33,554,432 B |
| Same cache and concentrated queries, 12 extra tail bits | 411,776 B | 628,992 B | 1,040,768 B | 138,880 B | 33,554,432 B |
| 65,536 rows, four zero queries | 11,385,472 B | 148,992 B | 11,534,464 B | 1,920 B | 33,554,432 B |
| 259 rows, one failed gate | 133,248 B | 103,168 B | 236,416 B | 134,400 B | 132,608 B |

The signed-prefix adapter used separately cold backing with identical original rows, identical queries and the same within-call line reuse. The comparator's original K, original V, index and FP32 results match its published mixed-group receipt. The four-head query and output add 1,024 B and 2,048 B respectively. On the single-head control these are 256 B and 512 B. A 65,536-row categorical seal read 16,777,216 B of original keys and produced a 262,784 B resident index. The signed-prefix seal read all 33,554,432 B of original K/V and retained a 527,104 B index. Both writers also charge receipt and retention of the incoming raw source separately. For the 259 appends, summing \(\lfloor259/2^j\rfloor\) roots of each size \(2^j\) gives 515 actual seals and 591,104 B of key purchases. Padded gates and ID maps cost 331,776 B in writes. Directory reads and writes are 44,928 B and 45,056 B. The compact export is charged separately and matched direct sealing. [Writer fields and comparator](../../categorical/packed-receipt.json)

The large fixtures are synthetic native BF16 inputs. The bills measure the specified source, index and entropy protocols with within-call staging. Wall time, decoder incidence, processor-cache traffic and working-memory traffic are outside this measurement. The formal distribution uses fair independent bits. The receipts exercise fixed PRNG streams. The four-head certificate controls output error in probability conditional on the call. For example, equal nonzero values yield the exact output even if almost all ordinary mass lies on unread rows. Li's first level must report every row of a flat pool. One categorical draw returns one row, and subsequent draws sample with replacement. The categorical issuer consequently establishes neither the specific Li hit transcript nor its missed Horvitz–Thompson mass. [K criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Li, §4 and Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

The prior-work distinctions check. Haris gives exact post-softmax identifiers in Theorems 2.2–2.3 using the Mussmann–Levy–Ermon Gumbel sampler, with expected cost \(O(\sqrt n+f(n,\sqrt n))\) under the paper's primitives. Algorithm 2 invokes coordinatewise median-of-means. Lee et al.'s Proposition A.3 gives the covariance identity used for the ordinary mean. Bertolotti et al. give dimension-free coordinatewise-median guarantees. Afshani and Phillips draw independent proportional-weight samples from a query range over previously weighted points. Here the current query determines the individual weights, and preparation is charged once before producing repeated proposals. [Haris, ICLR 2025, §2.1](https://proceedings.iclr.cc/paper_files/paper/2025/file/7620e67593bb2d2ce2eb2eb079678a3d-Paper-Conference.pdf) · [Mussmann et al.](https://proceedings.mlr.press/r15/mussmann17a.html) · [Lee et al., Appendix A.2](https://arxiv.org/html/2605.01910v1#A1.SS2) · [Bertolotti et al.](https://proceedings.neurips.cc/paper_files/paper/2025/hash/bc5d08497a00b419cfee286c8fe812bb-Abstract-Conference.html) · [Afshani and Phillips](https://doi.org/10.4230/LIPIcs.SoCG.2019.4)

## Reproduction

Run at the repository root with assertion-enabled CPython 3.12.16 and NumPy 2.3.5.

~~~sh
C=artifacts/kv-cache-reuse/li-k-search/categorical
R=artifacts/kv-cache-reuse/li-k-search/review/categorical
sha256sum --check "$R/SHA256SUMS"
sha256sum --check "$R/inputs.sha256"
sha256sum --check "$C/SHA256SUMS"
python3 -B "$C/check.py" | diff -u "$C/check-receipt.json" -
python3 -B "$C/replay.py" | diff -u "$C/packed-receipt.json" -
python3 -B "$R/check.py" | diff -u "$R/receipt.json" -
python3 -B "$R/meter.py" | diff -u "$R/meter-receipt.json" -
~~~
