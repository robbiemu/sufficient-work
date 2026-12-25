# What the pooled labels buy in a cold head read

At four fixed positive cutoffs the useful addition to validation probes was the batch's list of candidate labels. On the two pinned panels it reduced the number of candidates needing a full FP32 pass from 226 to 100 and from 462 to 385. An extra mean vector bought just one more completed row across the two panels and increased total time on both. A [separate information calculation](tc-fixed-probes.md) shows how much further a reader with the same observations could go.

These are single requests on the same Qwen code and prose traces as the [precision study](tc-head-replay.md). They reuse the [shared pivots and Jensen idea](../records/d9afdea2-9872-456c-acba-c515310bd8e6.md). The new comparison charges the strict guards, pooled labels, repeated reads and wide repair on the same CPU path. The [normalizer reuse experiment](tc-online-reuse.md) has a different arrival schedule. None of these comparisons establishes an advantage over the fastest unguarded GPU code.

## Exact comparison and a sharper group bound

For a frozen linear head let $p=\operatorname{softmax}(Wx)$, $q=\operatorname{softmax}(Wv)$, $a_i=W_ix$, $H=x^\top v$ and $r=q-e_t$. The validation label is $t$, the candidate label $y$. Clearing the positive candidate denominator gives
$$
 H(p-e_y)^\top r>\tau
 \quad\Longleftrightarrow\quad
 \sum_i b_i e^{a_i}>0,\qquad b_i=H(r_i-r_y)-\tau.
$$
There is no sign assumption on $H$. On an omitted group of $n$ entries with mean logit $\mu$, suppose the needed coefficients $c_i$ are nonnegative. Use $c=b$ to prove acceptance or $c=-b$ to prove rejection. With all $c_i>0$,
$$
 \sum_i c_i e^{a_i}\ \ge\ n e^\mu \left(\prod_i c_i\right)^{1/n}.
$$
The lower bound is sharp if only the sum constrains the logits. Equalize all $c_i e^{a_i}$. With some zero and some positive costs the infimum is zero but is not attained. Move the logits with positive cost down together and compensate at one zero. With a negative cost in a nonsingleton group the sum is unbounded below by increasing the corresponding logit while decreasing one other. Singletons are determined by the mean. These facts apply to real completions without range or correlation constraints. The [linear measurement argument](tc-linear-screens.md) gives the same equalizing condition.

For example, at zero mean with costs $1,e^2$, the minimum-coefficient times Jensen bound is 2. The exact lower bound $2e$ occurs at $(1,-1)$. The [Lean challenge](../lean/DecisionCertificates/StrictCutoff/MeanChallenge.lean) permits target logits whose sum is at most the actual sum and whose weighted exponentials all exceed or equal a shared floor. [`Mean.weighted`](../lean/DecisionCertificates/StrictCutoff/Mean.lean) uses the exponential tangent bound on the differences. `equalized`, `gain`, `solve` and `checked` give the sharp example, strict rule and fallback. A certified upper endpoint equal to the cutoff rejects. An inconclusive lower endpoint equal to the cutoff needs fallback. The full real optimization and attainment argument is separate.

### Cheaper screen used in the timing

Let $J$ be the inspected classes including every validation target. Put $D=\sum_J e^{a_i}$ and $P=\sum_J r_i e^{a_i}$. On the complement the residuals are in $[0,M]$, with $M$ their actual maximum, or zero for the empty tail. For any lower bound $L$ on the omitted mass, $0\le L\le T=\sum_{i\notin J}e^{a_i}$,
$$
 \min\!\left(0,\frac{P}{D+L}\right)
 \le p^\top r\le
 \max\!\left(M,\frac{P+ML}{D+L}\right).
$$
Indeed the missing numerator lies between zero and $MT$. For either extreme write the ratio as a mixture of its value at $L$ and its limit as $T$ grows. `Mean.convex` and `Mean.expectation` verify this argument even for signed $P$. Subtract $r_y$ and multiply by $H$ using all corners. With no omitted row use the observed value directly.

* **Validation probes** take the union of the validation labels and the 512 largest computed off-label validation probabilities per query. Set $L=0$.
* **Pooled** adds every candidate label in the arriving batch to this set before computing any candidate logits. Still use $L=0$.
* **Mean** uses the same pooled set. Compute one mean weight vector over the $n$ omitted rows and use $L=n\exp(\bar W^\top x)$. With no omitted rows use zero. The measured procedure uses this denominator bound. Computing a new geometric mean of the signed cutoff costs for each pair would have its own cost.

For a [small example](../artifacts/tc-decision-sprint/t-means-test.json) take eight classes, $W_1=(1,2)$ with all other entries zero, $x=(1,0)$, $v=\pm(1,1)$, $t=0$, $y=2$, and pad to 16 features. With one probe per query and the recorded tie choice, $J=\{0,1,7\}$ before pooling. For the positive feature direction, the three guarded upper endpoints are about 0.194020, 0.160090 and 0.094198. Only the mean test proves rejection at $1/8$. The widened intervals contain independent rational score enclosures. The seed 3669 test covers 324 enclosures, 5,184 decisions across four methods and 43 exact ties. A [separate replay](../artifacts/tc-decision-sprint/t-mean-review.txt) checks another 288 intervals, empty and singleton complements and failures of the arithmetic domain.

### Numerical obligations

Use the [strict arithmetic contract](tc-strict-product.md) on the selected rows and the complete validation rows. The ID selection depends on rounded probabilities. Any such set containing the required labels is valid. The actual omitted maximum is enclosed by applying the common multiplicative factor to the maximum computed probability on that complement. Accumulate $q_t-1$ as the negative off-label sum. The implementation forms positive and negative contributions separately, including the label offset. The candidate probabilities on the selected set plus the possible mass $L$ share a single normalization.

The mean vector needs an additional error argument. Computing the mean in binary64, projecting it onto $x$ and flooring to the $2^{-110}$ grid does **not** necessarily give a lower bound on the mean logit. In a [five-row regression](../artifacts/tc-decision-sprint/t-mean-overestimate.py), the omitted logits are all 1 but the computed center is $1+2^{-52}$. The proof instead encloses the true mean inside the same logit radius used by the FP32 screen.

Let $A=\max_i\|W_i\|_2$. Every term of the mean dot passes through at most 200,100 additions and a division for the mean, then a product and at most 1,024 additions for projection. With binary64 unit roundoff $u=2^{-53}$ the relative perturbation of each term in the expansion is below $2^{-34}$ by the geometric product bound. The average absolute dot sum is at most $A\|x\|_2$ by Cauchy–Schwarz. The weights are BF16-exact on a $2^{-39}$ lattice. Their sums cannot create a smaller nonzero lattice spacing, and a nonzero averaged entry has magnitude at least about $2^{-57}$. Even the smallest nonzero projected terms and partial differences are far from underflow. The extra floor contributes at most $2^{-110}\le2^{-46} A\|x\|_2$ for nonzero factors under the input bounds, and zero otherwise. These two errors fit the FP32 radius of the ordinary dots.

The [driver](../scripts/replay_tc_t2_means.py) evaluates the shifted exponential of the center as one extra entry. Multiplying by $n$ before normalization costs at most one additional unit roundoff. The reductions have at most 200,000 entries. The guard uses $(F_xF_v)^2(1+2^{-32})$ for sums of nonnegative products, with $F$ from the strict contract, before outward subtraction and the feature corners. This leaves room for the extra multiplication and label additions. Nonfinite factors or a failed domain check cannot justify an early answer. The span test on a partial bank alone says nothing about the span of a later full read. A required unsupported call can stop without an answer. The mathematical proofs do not verify the C++ and NumPy implementations.

## Matched cost

The [frozen plan](../artifacts/tc-decision-sprint/means-plan.md) fixes offset zero, validation indices 0, 12, 24, 36, the four original binary32 90th-percentile cutoffs, and the two panels of 1,152 candidate positions, 151,936 classes and width 896. A single full read serves any pending query for that candidate. The guarded dense baseline uses the same validation, FP32 candidate arithmetic, FP64 repeats and exact repair rule. The comparison starts from resident inputs. Each method pays the full head norm scan and four FP64 validation passes. It pays its own setup, guard and compaction, all candidate row products, including repeated probes, and all repairs. Positive and zero thresholds are separate requests. Only the positive requests are timed.

| Panel | Reader | IDs | Pending pairs | Full FP32 rows | Full FP64 rows | Total products | Query bytes | Seconds |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Code | Dense | 0 | 4,608 | 1,152 | 0 | 175,638,016 | 0 | 12.099 |
| Code | Validation probes | 1,679 | 328 | 226 | 0 | 36,879,488 | 6,638,744 | 2.723 |
| Code | Pooled | 2,124 | 135 | 100 | 0 | 18,248,192 | 8,237,184 | 1.440 |
| Code | Mean | 2,124 | 135 | 100 | 0 | 18,249,344 | 8,244,352 | 1.493 |
| Prose | Dense | 0 | 4,608 | 1,152 | 6 | 176,549,632 | 0 | 12.169 |
| Prose | Validation probes | 1,679 | 693 | 462 | 6 | 73,648,000 | 6,638,744 | 5.239 |
| Prose | Pooled | 2,104 | 545 | 385 | 6 | 62,438,528 | 8,165,344 | 4.484 |
| Prose | Mean | 2,104 | 544 | 384 | 6 | 62,287,744 | 8,172,512 | 4.519 |

Seconds are medians of four rotated returns after a warm-up on a single Spark CPU worker. The separate common input checks cost 255.623 ms and 262.695 ms, respectively. Including those checks and the harness ledger, the dense / pooled ratios are 7.29 and 2.62. Setup for pooled and mean cost about 7 and 59 ms in addition to the common per-method norm and validation work. Data loading, tuning and the independent reference pass are excluded. The warm-up compares every nonpending stage with the guarded FP64 reference. Each timed call checks the complete output against it after the stage timer, then emits a ledger with hashes. All 9,216 returned flags per method across both positive requests agreed. The FP64 reference separated every pair. The timed calls used no further exact repair. The [receipts](../artifacts/tc-decision-sprint/t-mean-receipts.py) match the archived cutoffs, earlier precision reference, pending IDs and final outcomes.

For $N$ candidates, $C$ classes, $Q$ queries, $K$ probes, $f$ FP32 returns and $g$ FP64 repeats, the product count here is $N(K+\mathbf1_{\rm mean})+(Q+f+g)C$. The repeated pooled probes number 212,400 and 810,040. Mean construction adds $C-K$ weight vectors. Query storage is $8K+4C+4dK+8Q$ bytes plus $8d$ for a mean. The full validation payload $8Q(C+2)$ and norm scalar are common. Resident inputs, transient tiles, masks, sorts, outputs and object overhead are separate. No persistent candidate state survives.

### Equal-size controls

The [diagnostic plan](../artifacts/tc-decision-sprint/floor-plan.md) fixes the extra count to 445 or 425 IDs, respectively. A uniform sample without replacement with seed 48261 leaves 226 / 462 full FP32 rows. Taking classes in descending order of the maximum validation probability leaves 216 / 448. Pooled labels leave 100 / 385. On the same physical pooled reads, using only one's own extra label leaves 121 / 413. Using only other candidates' extra labels leaves 155 / 423. The 126 code rescues divide into 54 requiring the own label alone among the two single-subset controls, 20 requiring the other labels alone, 51 possible with either subset and one requiring the combination. On prose the corresponding counts are 35, 25, 14 and 3. These are coverage comparisons, with no new timing claim.

At zero the pooled set leaves 1,127 / 1,116 rows. The [information calculation](tc-fixed-probes.md) distinguishes this failure of the observed data to determine an answer from a failure to separate a floating-point interval. The obvious next test at positive cutoffs is different information about the unobserved head. Further precision on the same pool has little headroom.

[Code measurements](../artifacts/tc-decision-sprint/t-means-code.json) · [Prose measurements](../artifacts/tc-decision-sprint/t-means-prose.json) · [Code controls](../artifacts/tc-decision-sprint/t-floor-code.json) · [Prose controls](../artifacts/tc-decision-sprint/t-floor-prose.json)
