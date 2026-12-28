# Before selection, can two disjoint batches point the same way?

**Yes.** On professional medicine, the output layer picked grid points 0–15 and the full score picked 19–34. Their centered full updates point the same way. On moral scenarios the selections were also disjoint, 49–64 versus 0–15. Their centered updates point in opposite directions. The [precheck](../t/theory/mixture.md) distinguishes these cases before constructing either selection.

This is a constrained answer to the diagnostic question in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). It applies when selecting **loss weights** on a known pair of batches. The [individual-example study](selection.md) is the relevant comparison for choosing among 64 unrelated losses. No agreement on optimizer steps, influence along a trajectory or training quality follows.

## What a practitioner checks

1. Fix a model, query and two base losses. A candidate must be $(1-t)L_A+t L_B$ with its weight fixed during differentiation. This describes varying the proportion of two strata or training sources in a batch objective. A nonlinear transformation of that loss or differentiating through $t$ can violate the condition.
2. Obtain the three gradients of the query and the two endpoints under each scoring map. A map here is either the output-only scorer or the full model scorer. Check the two three-vector Gram matrices for validity, nonzero query norms and positive definite endpoint blocks. This takes full probes. Reject an undefined request or withhold the certificate if the inputs fail. With the recorded rounded entries read as exact dyadics, all **57 of 57** passed. An error bound for unrounded derivatives is outside the guarantee.
3. To certify the same complete weak ordering for **all** weights from zero to one, compare the two score shapes. To certify a centered cosine of at least 0.80 for a top set on an equally spaced grid, perform at most two further score comparisons per map. On a failed test use the full selection. An undefined centered direction is reported separately. No candidate-level probe remains once the base Grams are available.

Write $A,B$ for the endpoint gradients, $D=B-A$ and $q$ for the query in one map. The score is proportional to $q^\top(A+tD)/\|A+tD\|$. Its derivative has the sign of a linear function. This makes the score constant, monotone or single-turn. Two increasing scores always agree in order. Two interior peaks also need matching locations and matching cross-branch ties. The [proof](../t/theory/mixture.md#the-complete-order-test) derives an exact two-number test for this last case, including the analogous valleys. It gives a counterexample with both peaks at $1/2$ and a reversed pair. The [general bank classification](../t/theory/mixture-cone.md) treats arbitrary nonnegative mixtures and singular Grams separately.

On a grid of $n$ points the centered **full** update of a chosen set $S$ is exactly
$$
 \left(\frac{1}{|S|}\sum_{i\in S}\frac{i}{n-1}-\frac12\right)(B_{\rm full}-A_{\rm full}).
$$
The cosine is $+1$ for equal nonzero signs, $-1$ for opposite signs. At a peak the top set is an interval. At a valley its complement is an interval. Comparing the scores at the endpoints of a sliding window determines which way to move it. Testing just where its mean crosses the grid center suffices to decide the sign. The [precise comparison rules](../t/theory/mixture.md#a-separate-direction-test-using-at-most-two-comparisons-per-map) include boundary ties, broken toward the smaller index. In professional medicine the offsets are $-49/128$ and $-11/128$. Equal directions can have quite different magnitudes.

## Frozen test and failures

[Design](../plans/selection-supplement.md) · [Execution order](../plans/execution.md) · [Logged decisions](mixture.json) · [Theory audit](../reviews/mixture/review.md) · [Independent replay](../reviews/mix-replay/review.md)

Use the same checkpoint, tasks and original queries as [the main test](selection.md). Sort the pool by length before truncation, then candidate index. Use the means of the shortest four and longest four losses as endpoints. The 65 weights are $i/64$. Pick 16. The length labels refer to original input lengths. With the 64-token cap, 26 of 228 short and 226 of 228 long examples were truncated. On six tasks this affected all eight examples, including both examples in the opening paragraph. This test cannot isolate a causal effect of sequence length.

| Split | Tasks | Full order pass | Identical grid order | ≥12 hits | Kendall ≥½ | Direction pass | Opposite | Undefined |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Development | 5 | 2 | 2 | 3 | 3 | 4 | 1 | 0 |
| Audit | 26 | 11 | 11 | 17 | 20 | 22 | 3 | 1 |
| Final | 26 | 12 | 12 | 20 | 22 | 22 | 4 | 0 |
| All | 57 | 25 | 25 | 40 | 45 | 48 | 8 | 1 |

The order test approved 25 tasks with zero wrong assurances and 32 full fallbacks. Fourteen increasing and eleven decreasing pairs passed. Every other task exhibited a strict grid reversal. The grid alone need not reveal a disagreement elsewhere. The separate direction policy approved 48, also with zero wrong assurances and nine fallbacks. There were **12/26 and 22/26** approvals on the unseen tasks, with zero wrong in each case. The four final reversals were US foreign policy, moral scenarios, high school macroeconomics and international law. Audit high school biology had zero centered full selection. In all, 34 tasks had identical sets. Eight tasks gave the same direction despite fewer than 12 hits. These are exact checks of the recorded numerical geometry. They involve no estimated population error probability.

## What it costs

Each attempt uses one full query and eight full examples, for 513 completed examples. An interrupted run retained its completed tasks. Including nine reserved examples for the interruption charges **522** against the supplemental allowance. Peak resident size was 4,626,756 KiB. There were six setup groups costing 23.633 s. Completed task intervals totaled 673.062 s including evaluation. Of these, 401.350 s went to probes, 270.104 s to the full Gram and 0.818 s to a combined head Gram and memory release interval. Combined test arithmetic used 0.00447 s. Evaluation took 0.1553 s. The [driver](../t/night_mixture.py) and [reporter](../t/mix_report.py) retain the full charge breakdown.

The following **reconstructed schedules** exclude common setup, verification of already issued decisions, interrupted attempts and unassigned overhead. The direct full comparator reuses the same full Grams. Both sorts ran for validation, with the full sort first.

| Strategy | Completed-task seconds | Included full fallback sort |
|---|---:|---:|
| Direct with no head or release interval | 671.9933 | all full sorts |
| Direct charged the entire joint head and release interval | 672.8114 | all full sorts |
| Certify complete order | 672.8164 | 0.0480 s |
| Certify direction | 672.8171 | 0.0129 s |

**No runtime saving is established.** Full endpoint probes dominate. The baseline can also locate the interval in logarithmically many comparisons. The value of the diagnostic here is an exact advance answer about agreement, with one check reusable on a continuum of related candidate losses. A useful next test would charge the same endpoint acquisition to a workload that already needs those gradients for a separate purpose.
