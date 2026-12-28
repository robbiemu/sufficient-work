# How many complete products remain after the pooled read?

On the two [cold positive-cutoff requests](tc-mean-screen.md), the pooled screen asks for 100 and 385 full candidate products. Of these, **96 and 379 are necessary** given the same pooled classes and validation logits in the exact linear-head model below. The same conclusion holds when each extra observation can be an adaptive full head product at **any** feature. At zero the ability to share observations changes the answer.

The restriction on additional observations matters. Neither the lower bound nor its matching strategy imposes BF16 weights, a global weight norm, an arithmetic contract, or a bound on the range of logits. Actual timings are separate. The analysis diagnoses what can be learned from the specified information. A new summary paid for by a pass over hidden weights changes the problem.

## One example and a shared validation panel

Write $r=q-e_t$ for the validation residual, $y$ for the candidate label, $H=x^\top v$ and $b_i=H(r_i-r_y)-\tau$. The exact decision is the sign test $\sum_i b_i e^{a_i}>0$ at candidate logits $a=Wx$. The validation residuals, feature products, labels and thresholds are given. A row read in this section means revealing one candidate logit. First allow every unread candidate logit to vary independently over the finite reals, including across candidates.

A sound reader on an accepted example must have read **every negative coefficient's logit**. Otherwise sending just that logit high reverses the decision. On a rejection every strictly positive coefficient's logit is necessary by the same argument. This also applies to an adaptive reader. The answer is available to the offline cost counter only. For several queries take the union for each candidate, charging each distinct ID once. An excess over 4,096 implies a forced full read under the specific policy of stopping within 4,096 probes or reading the entire vector.

The [first diagnostic](../scripts/audit_tc_t2_pooled.py) uses outward bounds on $r$ and $H$, comparing residuals to $r_y+\tau/H$ if the sign of $H$ is known and using all corners otherwise. Treat $b_y=-\tau$ exactly. All other signs separated on the two panels. The full guarded FP64 reference supplies the decisions for this accounting. For $N=1152$, $C=151936$ there are 175,030,272 candidate/class pairs before the validation charge.

| Panel and cutoff | Mandatory distinct pairs | Candidates over cap | Distinct pairs with cap-or-full rule | Candidates missing an adverse ID in the pool |
| --- | ---: | ---: | ---: | ---: |
| Code, zero | 162,380,518 | 1,106 | 168,052,538 | 1,110 |
| Prose, zero | 165,863,232 | 1,113 | 169,106,402 | 1,113 |
| Code, positive | 11,438,347 | 75 | 11,439,599 | 75 |
| Prose, positive | 42,920,543 | 282 | 42,925,930 | 282 |

These are lower bounds. In particular having every adverse ID can still be insufficient.

## Sharp test with a fixed observed set

Suppose $J$ is a nonempty proper set whose logits are all observed. Define $D=\sum_J e^{a_i}$, $s_i=H(r_i-r_y)$ and $s_J=\sum_J e^{a_i}s_i/D$. For one decision compute the three numbers
$$
 s_J,\qquad \min_{i\notin J} s_i,\qquad \max_{i\notin J} s_i.
$$
If their minimum and maximum coincide, the score is that constant. Otherwise its possible values form precisely the **open** interval between them. This refines the [earlier shared hull](../records/d9afdea2-9872-456c-acba-c515310bd8e6.md) by keeping track of which endpoints can occur.

Indeed, the score is a convex combination of the observed aggregate and all individual unseen $s_i$, with strictly positive weights. Every such weight vector is feasible. Given weight $\lambda$ on the aggregate, set the omitted masses to $D\lambda_i/\lambda$ for the remaining weights $\lambda_i$. Interior values admit all-positive weights by first placing arbitrarily small equal weights on the remaining terms and interpolating between the two extrema. If the minimum is the cutoff and the maximum is larger, all finite completions accept. If the maximum is the cutoff, all reject. Thus **strict straddling** is necessary and sufficient for ambiguity. A vector of decisions is determined exactly when each coordinate is determined. Joint attainability of all combinations is unnecessary.

For example, take three uniform classes, label and target 0, $H=1$ and cutoff $5/8$. The actual score $2/3$ accepts. Read class 0 and either other class. All adverse IDs have been seen. The observed-only score is $1/2$, and concentrating on the hidden class gives limiting score 1. Setting just its logit to $-2$ gives $(1+e^{-2})/(2+e^{-2})<5/8$. This example can keep the validation logits at zero by taking $x=e_0$, $v=e_0+e_1$ and adding $(-2,2)$ to the hidden row. The [corrected control](../scripts/audit_tc_t2_extrema.py) chooses the actual hidden ID when the validation probabilities tie. A first control hardcoded the symmetric class, which could already be visible. The revised run gave identical panel results.

### From independent completions to a common head

Now require a shared linear head. Grant the complete weight rows in $J$, all validation logits and the features. The same $J$ applies to every candidate. The hidden rows are arbitrary independent real vectors. Further access consists solely of observing complete products $Wz$ for directions chosen from public data and previous responses. Exact side computations, including exponential sign comparisons, are free in this count. Let $V$ be the span of the validation features and $A$ the candidate indices with at least one strictly straddling test above.

The minimum number of further products to report every decision is exactly
$$
 \dim\big(V+\operatorname{span}\{x_i:i\in A\}\big)-\dim V. \tag{1}
$$

**Sufficiency.** Classify every nonstraddling pair. Extend a validation basis by a subset of the ambiguous features, and request those products. Linear combination recovers all missing logits at every remaining feature, so direct evaluation finishes the batch.

**Necessity.** Freeze a deterministic transcript and let $U$ be the span of $V$ and all its observed directions. For any $i\in A$ outside this span there is a vector $h$ annihilating $U$ with $h^\top x_i=1$. For each unseen row $k$, add $(a'_k-W_k x_i)h$ to that row. This realizes *any* desired unseen logits $a'_k$ at the given candidate. It preserves every validation logit, the observed weight rows and all answers on the transcript. The changed head therefore induces exactly the same adaptive choices. Strict straddling permits a finite completion reversing that flag. This contradicts universal correctness, so all such $x_i$ must lie in $U$. Dependent products cannot increase its dimension.

The result also holds with rational heads, features and probes. Solve for a rational $h$ and approximate the strictly separated completions by rational ones. Allowing unrestricted real coefficients on a rational-only domain would let one encode an entire rational vector in a single scalar. Giving separate weight-dependent advice, finite alphabets, or extra class probes invalidates this proof. For example, in the three-class model above take $v=e_0$, $x_1=e_0+e_1$, $x_2=e_0+2e_1$. Both tests can be ambiguous but the incremental rank is one. Conversely if an unknown pair of entries is promised to belong to $\{0,1\}^2$, one measurement with coefficients $(1,2)$ distinguishes all four possibilities, even in two independent feature directions.

## Exact counts on the pinned features

The [extrema pass](../artifacts/tc-decision-sprint/extrema-plan.md) used the stored probe IDs and compared against the earlier screen masks. It recomputed the observed conditional softmax in guarded FP64 while retaining the full validation distribution, with the same direct off-target residual sum. For each unread residual extremum take the extremum of the lower bounds and the same extremum of the upper bounds. Subtract the label interval and multiply by the feature interval using all corners. Claim ambiguity only with a certified limit strictly on each side. This step uses no dense answer flags. Every one of the 4,608 pairs per cutoff and panel was classified. This is a check under the [arithmetic assumptions](tc-strict-product.md).

For a further comparison add rows to 4,096 total IDs, choosing the largest remaining maximum computed validation probabilities. The last two columns count **additional complete products** in (1). The earlier columns count candidates, regardless of linear dependence. Fallback under the measured screen and ambiguity with exact data are separate.

| Panel and cutoff | Pooled fallback | Pooled ambiguous | Enlarged fallback | Enlarged ambiguous | Pooled rank | Enlarged rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Code, zero | 1,127 | 1,117 | 1,125 | 1,115 | 892 | 892 |
| Prose, zero | 1,116 | 1,114 | 1,116 | 1,114 | 892 | 892 |
| Code, positive | 100 | 96 | 96 | 92 | 96 | 92 |
| Prose, positive | 385 | 379 | 356 | 350 | 379 | 350 |

The [rank test](../scripts/audit_tc_t2_span.py) was [fixed after the masks were available](../artifacts/tc-decision-sprint/span-plan.md). The features are exact binary32 numbers with odd-prime-invertible denominators. Reduce them modulo 65,521 and 65,519. A nonzero minor in either field proves nonzero determinant over the rationals, hence over the reals. The four validation rows are independent. Every reported combined rank meets the upper bound $\min(896,4+|A|)$. The [separate verifier](../artifacts/tc-decision-sprint/t-span-receipts.py) uses a different conversion and pivoting order to evaluate each named minor directly. All 16 determinants were nonzero across the [code](../artifacts/tc-decision-sprint/t-span-independent-code.txt) and [prose](../artifacts/tc-decision-sprint/t-span-independent-prose.txt) replays. A zero residue alone would prove nothing about real singularity.

For the independent-logit rule requiring payment for every observed ID, a forced count $f$ implies $N|J|+f(C-|J|)$ distinct products or $N|J|+fC$ if rereading the entire class set. In the shared model substitute (1) for $f$ under the same accounting for whole products. At the positive cutoff the latter rereading bill grows from 17,032,704 to 18,696,704 for code, and shrinks from 60,007,552 to 57,896,192 for prose when enlarging. Validation work, precision repair and reconstruction of dependent logits are extra. In particular at zero a saving in products does not imply a saving in time. The observed mask audit and the rank calculation are diagnostics. Neither runs inside the timed selector.

See the [independent review and commands](../artifacts/tc-decision-sprint/t-fixed-review.md), extrema receipts for [code](../artifacts/tc-decision-sprint/t-extrema-code.json) and [prose](../artifacts/tc-decision-sprint/t-extrema-prose.json), and the lists of minors for [code](../artifacts/tc-decision-sprint/t-span-code.json) and [prose](../artifacts/tc-decision-sprint/t-span-prose.json). A decisive boundary for (1) is whether real-valued completions still exist after imposing a constraint actually available to the arithmetic guard.

The [bounded completion test](tc-bounded-head.md) preserves the exact maximum row norm and caps all supplied logits. It reproduces all pooled ambiguities **before** any extra full products, allowing rational replacement heads. Further observations constrain the replacements, so the adaptive claim remains specific to the unrestricted model.
