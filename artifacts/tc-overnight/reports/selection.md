# What can be predicted before selecting the data?

**For the frozen 64-example tasks, a uniform pilot of 32 candidates gave a usable individual ranking diagnostic.** It passed 19 of 26 unseen subjects. Every pass met the prespecified Kendall target. The pilot uses only the sampled candidates and the query. Completing the head scores on a pass and the full scores otherwise saved 608 of 1,664 full candidate evaluations. All 26 head rankings actually met this target, so these data tell us little about detecting a bad ranking. A finite counting argument controls the chance of accepting one.

**Update agreement is a different question.** The separate task-bank audit authorized output-layer selection for the centered direction. All 26 final subjects reached cosine 0.80. Buying the audit cost more time than direct full scoring on the whole bank. In a different workload, [mixing two batches](../t/theory/mixture.md), the selected updates can be exactly opposite. Even knowing both rankings gives limited information about full updates when candidates differ.

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks about predicting rankings or update directions ahead of selection, the role of internal computations and conditions for agreement. Its [Appendix F.2](https://arxiv.org/html/2610.03702v1#A6.SS2) motivates removing the common gradient component. Here we use the complete finite pool mean and the whole selected batch at one checkpoint. There is no training trajectory, optimizer, test accuracy or reinforcement learning claim. [Project T](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) instead asks for **individual exact score-cutoff decisions**. See the separate [cutoff argument](../t/theory/cut-order.md).

## What to check first

1. Freeze a checkpoint, the candidate pool, a validation loss and the order convention. The tested unit is 64 candidates, a top set of 16, one response token and increasing candidate position as tie priority. Compute a candidate score by the cosine of its loss gradient to the query gradient. Require valid, nonzero denominators. For an individual pilot each queried pair of scores must equal the restriction of the two fixed population orders. Reordering computational batches must preserve that property. Invalid evidence withholds the assurance.
2. Choose the quality target and the diagnostic **before** probing. A task bank with exchangeable sampling by design can support a bank guarantee, using a uniform audit from that *finite list*. An individual request can instead use a uniform candidate pilot. An existing tentative head order permits a different stratified recall check. None permits picking the best rule after viewing its answers.
3. Charge the query, all full-gradient probes and any unscored candidates. On refusal keep the full scores from the pilot and complete the full reference. Retaining full inputs, running a diagnostic and validating the answer are separate costs. A probability limit on a bad panel does not bound the fraction of mistakes conditional on passing. All assurances on an all-bad population could be wrong.

Short supervised pools with a small common answer vocabulary naturally reuse the output layer and repeatedly compare candidates to the same kind of validation loss. This makes an output-layer score cheap to obtain during full scoring and makes label agreement plausible. It also creates a shortcut, quantified below. The finite-sampling proofs do not assume that the two gradient orders agree on average.

## What was fixed and measured

[Primary plan](../plans/training.md) · [Supplement](../plans/selection-supplement.md) · [Schedules](../plans/execution.md) · [Draws](../plans/draws.json) · [Authorization](../t/authorization.json) · [Decisions](selection.json) · [Independent check](../reviews/final-panels/review.md)

We used [Qwen2.5-0.5B base](https://huggingface.co/Qwen/Qwen2.5-0.5B/tree/060db6499f32faf8b98477b0a26969ef7d8b9987) at a fixed revision with 494,032,768 parameters. Five [MMLU](https://huggingface.co/datasets/cais/mmlu/tree/c30699e8356da336a370243923dbaf21066bb9fe/all) subjects were for development. Before measuring the other 52, a saved random permutation allocated 26 to the audit and 26 to the final disjoint bank. Within subject, the first development question supplies the query. A fixed hash rule chooses 64 test rows as candidate examples. Neither training nor model pretraining exposure is evaluated here. The separate validation split supplies the quantization workloads. No subject was dropped.

The reference is the [numerical full-gradient scorer](../t/night_score.py) for next-token negative log likelihood, including token-pair contractions, biases, normalization parameters, shared input and output embeddings, and their cross terms. The inexpensive scorer uses the output contribution as if it had a separate copy. It is not a literal orthogonal projection of the tied weight gradient. CPU FP32 model evaluation and recorded higher-precision contractions define the comparison. The [development check](../t/development-gradient.json) compared 15 explicit squared norms, with maximum relative discrepancy below $4.70\cdot10^{-6}$. A separate [eight-row control](../t/development-slabs.json) checked 234 Gram entries. Two early implementations failed a folded-score equality check on [anatomy](../t/rejected-01.json) and [machine learning](../t/rejected-03.json). Their orders happened to match. The [independent review](../reviews/final-panels/review.md#decisions-and-numerical-controls) distinguishes them from the accepted replays. None of these checks is a uniform real-arithmetic error bound.

For the two selections $S,F$ use the **full** gradients $g_i$, even when $S$ was chosen by the head. Denote their means by $a,b$ and the 64-row mean by $m$. The primary direction comparison is $\cos(a-m,b-m)$, with an undefined direction counted as a miss. We also measured $\cos(a,b)$. Conditional on the stored Gram entries, the 0.80 test for two vectors with squared norms $u,v$ and dot $c$ is $u,v>0$, $c\ge0$, $25c^2\ge16uv$. This avoids a rounded square root at the decision.

| Observed comparison to full | Hits ≥12/16 | Kendall ≥½ | Same set | Same entire order | Centered ≥0.80 |
|---|---:|---:|---:|---:|---:|
| Audit head | 25 | 26 | 7 | 0 | 26 |
| Audit label only | 19 | 2 | 5 | 0 | separate control |
| Final head | 25 | 26 | 9 | 0 | 26 |
| Final label only | 19 | 3 | 3 | 0 | separate control |

Each row has denominator 26. Head-only would have one recall and one joint failure in each bank. The final median overlap was 15, median Kendall 0.82639, median centered cosine 0.99256 and minimum centered cosine 0.85465. Minimum raw cosine was 0.80107. A full scorer gives 16 hits, Kendall one and identical directions on these nondegenerate comparisons.

## A prospective audit of unseen tasks

On each of the four prespecified endpoints permit head scoring on the final bank **only when every audit task passes**. With six or more fixed failures among 52, the chance of none in a uniform 26 is at most
$$
       \binom{46}{26}/\binom{52}{26}=253/22372.
$$
A union bound over the four endpoints gives $253/5593<0.046$. Except on this event, every authorized endpoint has at most five failures in the remaining 26. This is a design-based guarantee over the random split. The bank and outcomes must be fixed independently of that split, even for outcomes obtained later. The saved dependencies verify the ordering of decisions in the code and the digests used by final receipts. Independence of the actual draw is an assumption. The authorization does not extend to an arbitrary new task.

The audit authorized Kendall and centered direction. On each it gave 26 passes, zero abstentions and zero wrong assurances in the final bank. It withheld recall and joint recall-plus-direction after [high school physics](../t/panels/audit-14.json) reached 11 hits. Each of those two endpoints gave zero passes and 26 full fallbacks. Its error among passes is undefined. [College chemistry](../t/panels/final-08.json) had 11 hits, yet Kendall 0.86905 and centered cosine 0.96125. This is a one-hit miss, a substantial order pass and a direction pass on the **same candidates**.

The full multi-endpoint audit took 4,910.050 seconds of charged trace time including reused work and measuring both selections' full updates. Final head scoring and encoding took 612.254 seconds. Total 5,522.304 versus 3,179.048 for direct full scoring and encoding over all 52 tasks. Full fallback raises the audit route to 6,496.918. The successful audit route costs **1.737× direct** on these traces. These totals exclude separate process setup. Successful panel metadata additionally record 31.221 seconds of audit setup and 31.605 seconds of final setup. The [acquisition ledger](../plans/ledger.md) includes stopped runs. Do not add overlapping timers. Dropping the update acquisition to analyze a ranking-only policy changes what was bought. The [review](../reviews/final-panels/review.md) gives 2,816.901 seconds for the resulting arithmetic comparison before checks and overhead. This is not a standalone deployment measurement.

## Individual diagnostics and what they cost

Each rule below was specified before seeing the withheld tasks. These are separate policies. Only the pairs and uniform pilots can issue a decision before scoring *any unsampled candidate*. Both get the pilot's head keys in the full pass.

| Pilot and goal | Bound on a bad panel | Audit passes | Final passes | Final fallback | Full candidates, logical / padded | Head candidates outside full |
|---|---:|---:|---:|---:|---:|---:|
| 10 insiders, 22 outsiders, recall | 0.046334 | 13 | 14 | 12 | 1,216 / 1,216 | 1,664 |
| 16 independent pairs, Kendall | 0.009918 | 5 | 1 | 25 | 1,627 / 1,692 | 40 |
| 32 uniform, Kendall | 0.049743 | 13 | 19 | 7 | 1,056 / 1,056 | 608 |
| 10+22 weighted, Kendall | 0.049535 | 3 | 5 | 21 | 1,504 / 1,504 | 1,664 |
| Direct full | — | — | — | — | 1,664 / 1,664 | 0 |

Counts in the last three columns concern the final 26. Every pilot and full baseline includes 26 full queries. The stratified rules also require 26 head queries. Counts include all deeper-layer probes, withholding and completing all missing scores. Physical calls pad to multiples of four. The pair policy actually uses **28 more** padded full candidate positions than direct. The head-only baseline uses 26 head queries and 1,664 head candidate evaluations. All four pilots gave zero wrong assurances among passes and per attempt in each bank, including abstention by the recall pilot on both actual recall failures. The retrospective multiple-policy comparison cannot authorize a new combined rule.

* **Recall.** Sample the stated counts uniformly within strata after scoring the heads. Allow at most one outsider–insider crossing. On a bad order at least five outsiders outrank five displaced insiders. The two marked sample counts are independent hypergeometrics. Their product must be at most one on a pass. Putting the five incoming outsiders directly above the five displaced insiders at the cutoff realizes this tail exactly, $1189/25662$. Allowing two crossings permits $231263/2360904$ on the same bad panel. [Lean challenge and sharp count](../t/pilot/README.md) · [Review](../reviews/pilot-lean/review.md) · [Corrected proof](../t/theory/pilot-rank-revised.md). The old text printed 27 trailing outsiders. There are 43. The implementation and all decisions were unchanged.
* **Pairs.** Require agreement on all 16 uniform draws with replacement. A failing panel has at least 505 discordances among 2,016 pairs, hence risk at most $(1511/2016)^{16}$.
* **Uniform.** Probe the first 32 distinct candidates of an independent uniform permutation. Accept at most 48 discordances in these 496 pairs. A [graph counting bound](../t/theory/pilot_kendall.md) sums the hinge $(61-X)_+$ over uniform samples, giving the [reported risk](../t/theory/uniform32.txt) after division by 13 and the number of samples. In brief, shifting neighbors onto one vertex can only increase the sum of convex functions of induced counts. The shifted graph has an isolated or universal vertex. Branch on the sampled presence of that vertex and bound each resulting smaller problem recursively. This argument allows dependence among all sampled pairs.
* **Weighted.** For the stratified draw let $X,Y,Z$ count respectively inside, outside and cross discordances. Require $646X+905Y+764Z\le26000$. The [subsampling calculation](../t/theory/pilot_kendall.md#relating-the-uniform-bound-to-stratified-probes) conditions a uniform 29-subset to fit in the pilot, then applies the same hinge argument.

A uniform pass buys **32** avoided full candidate computations. At an assurance probability $p$ it saves $32p$ per request on average. Sorting 32 keys and counting inversions with a merge takes $O(32\log 32)$ comparisons, or 496 pair tests directly. The precomputed combinatorial bound is an offline cost. A pilot showing two identical restricted orders may still produce a wrong assurance on a bad population. The probabilities are over the pilot draw on the fixed panel. A deployment that retries until it passes breaks the guarantee.

## Why high overlap can be misleading

[Label and truncation report](explanation.json) · [Independent review](../reviews/explanation/review.md)

Both methods filled the maximum possible number of query-label matches on all 57 tasks. With $m$ such candidates, the observed quotas alone force $m$ hits when $m\le16$, or at least $32-m$ when $16<m\le32$. For example both sets in [college computer science](../t/panels/final-13.json) draw 16 of 20 matches, forcing 12. They actually shared 15. This is retrospective since the full quota is unknown before scoring. These quotas alone suffice on 18 of 26 final panels. Outside those 18, the head reached the target on 7 of 8 compared with 1 of 8 for the label rule. Label matches alone explain neither complete order agreement nor all the useful selection behavior.

The input limit shortened 1,026 of 1,690 final input sequences. All 65 questions in [moral scenarios](../t/panels/final-14.json) collapsed to the same capped token sequence. Its 487 tied same-label pairs account for all but one of the 488 shared ties. No final tie crossed a top-set boundary. On the 23 tasks without duplicate capped prompts the head reached 12 hits on all 23, the label control on 18. That subgroup was inspected afterwards. All primary denominators retain the collisions.

## Which internal computations matter?

[Layer plan](../plans/layer-profile.md) · [Summands](layers.json) · [Profile summary](layer-summary.json) · [Proof](../t/theory/layer-metrics.md) · [Numerical review](../reviews/final-panels/review.md)

For the original final selections the tied embedding supplied 68.21% and 68.67% of summed centered squared norms, but only 23.93% of their squared difference. Other blocks distinguish the updates more than their share of total norm suggests. Varying one block at a time misses some reversals. A two-vertex test suffices to find a failing comparison over each allowed metric simplex by fixing the squared norm ratio. The exact tests use dyadic versions of stored contributions. They reproduced both original orders. A mix was needed for 249 possible reversals over unrestricted reweightings and 82 when every multiplier stays at least half the mean.

| Allowed full-model metric | Sufficient recall test | Sufficient Kendall test | Same set | Centered cosine for original sets | Raw cosine for original sets |
|---|---:|---:|---:|---:|---:|
| Unit weights | 25 | 26 | 9 | 26 | 26 |
| Mean one, minimum ½ | 18 | 7 | 2 | 25 | 24 |
| Any nonnegative, mean one | 1 | 0 | 1 | 19 | 19 |

All entries count final tasks out of 26. The direction columns hold memberships fixed. A failed sufficient order bound can arise from combining mutually incompatible reversals. Only the original equal metric supplied selection decisions. The observer copies took 0.013602 seconds inside acquisition, plus full gradient and update measurements and later analysis. Such profiles have a reuse case after acquiring the evidence. They supply no initial savings.

## A barrier specific to updates

With an already available strict head order, requiring 100% coverage on *every perfect top set* at 5% bad-panel risk needs at least 31 full candidate probes for 12 hits. For exact top sets or centered cosine at least 0.80 the corresponding sharp price is **62**. With 32 the best worst-case coverage of perfect sets for the centered criterion is 7.5%. Even equal full norms and a genuine head projection do not remove this barrier. It is proved in a candidate oracle allowing arbitrary real scores and hidden gradients, including a constructed classifier. Without the unprobed head keys, the corresponding direction price for all perfect sets rises to 64. Assume the compared directions exist. [Recall game](../t/theory/minimax.md) · [Update obstruction](../t/theory/direction-cap.md) · [Pre-ranking result](../t/theory/prehead.md) · [Review](../reviews/direction-cap/review.md)

This is a worst-case obstruction to a cheap universal per-task direction test in that oracle. It is consistent with high empirical agreement here. Structural information can restore stronger answers. The [group signal test](../t/theory/signal.md) bounds within-label variation relative to a common centered component, and the [two-batch diagnostic](../t/theory/mixture.md) uses the one-dimensional span of centered updates. Neither follows from head logits alone on unrestricted deep networks.
