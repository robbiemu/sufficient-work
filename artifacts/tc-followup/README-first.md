# What can a cheaper decision safely promise?

**Local follow-up to [draft PR #22](https://github.com/robbiemu/sufficient-work/pull/22) at [8e0069e](https://github.com/robbiemu/sufficient-work/tree/8e0069e1566e73d77940a5c363b619a09b0ceaa7).** These are proposed changes to the presentation and evidence. The draft, original experiments and question statuses are unchanged.

The strongest claims concern three limits. An accurate ranking can still point training in the wrong direction. The geometry of two products alone can fail to determine the price of reusing a quantized weight. Even returning a single best calibration choice with its price can require keeping most of the information needed to price every choice.

[Response to the PR review and proposed correction](reports/review-response.md) · [Criteria and formal review steps](reports/closure.md) · [Reproduce the checks](checks/README.md) · [Worker accounting](worker/README.md)

## 1. What does a ranking check buy?

Suppose the readout order is known for 64 candidates before probing, the query and true scores are fixed, ties have a fixed priority and each probe reveals one full gradient. Require at most 5% approval probability on **each fixed bad panel**, allowing adaptive probes. The approval obligations in the second column matter.

| Assurance | Must approve with certainty | Sharp cap before fallback |
|---|---|---:|
| Kendall $\tau\ge1/2$ | Every identical pair of orders | **14** |
| Recover at least 12 of the best 16 | Every perfect top set | **31** |
| Recover all 16 | Every perfect top set | **62** |
| Centered update cosine at least .8 | Every perfect top set on the defined-update domain | **62** |

The first test samples seven positions in each half, favoring the extremes. A 505-inversion order passes with probability 4.9501%. Reuse the same random ticket for both halves and that example passes 9.9987% of the time. At 13 probes every admissible rule exceeds 5% on some panel. The other three rows have different promises. A single inversion at the cutoff can preserve 15 winners and **reverse the centered update**. These are limits on a class of diagnostics under stated observations. They leave room for structure, other coverage requirements and other observations.

[14-probe upper bound](probes/known-order/README.md) and [lower bound](probes/known-lower/README.md) · [Runnable rule](probes/rank-policy/README.md) and [audit](reviews/rank-policy/review.md) · [Selection article and 31/62 proofs](papers/selection.md) and [audit](reviews/selection-audit/review.md)

**Coverage changes the recommendation.** On 104 archived Pythia first queries the exact 14-probe rule has just $2.657\times10^{-6}$ expected readout approvals **in total**. The readout meets the ranking goal on 4. A deeper proxy chosen by query energy would yield 33.81 expected approvals, with all 104 rankings good. This is an exact retrospective calculation. A refusal finishes the other 50 full gradients. The 5% risk is conditional on a bad panel. It does not bound the error among approvals. [Coverage and full costs](probes/known-coverage/README.md) · [Independent check](reviews/known-coverage/review.md)

**The more permissive 32-probe pilot was timed.** On 64 primary Pythia requests it refused the 63 bad readout orders and the only good one. On four fresh sources at two sizes, a query-selected suffix released 7 of 8 rankings, with zero wrong releases and no bad rankings to test. Including fallback, this cost eight queries, 288 full and 224 partial candidates against 512 full candidates with the same queries. Two resident timing rotations saved 9.96% and 12.47%. Elsewhere, two of nine fixed-suffix ranking approvals on the larger transfer model missed the centered-direction goal. [Outcomes, splits, clocks and failures](reports/measurements.md) · [Fresh pilot audit](reviews/fresh/review.md)

**One mechanism has supporting evidence.** On 32 paired comparisons, adding weight-defined directions of the attention key gradients throughout the stack raised ranking successes from 3 to 32. Centered agreement reached 29. This still traverses every block. Rescaling parameters can preserve the model function and change the gradient comparison. A [conditional prediction model](query-orientations/README.md) allows common bias, but the data challenge its more optimistic precision assumption. There is no validated universal distributional rule or downstream training result for [LESSER §6](https://arxiv.org/html/2610.03702v1#S6).

**Repository T asks for a strict cutoff.** The seven-probe result is for a prepared affine score. Use the [binary64 clarification](reports/review-response.md) in a successor record before requesting resolution. Mixing raw stored dots instead of the normalized endpoint keys changes 1,165 of 31,440 masks. A separate first-query result at cosine $1/4$ requires no prior candidate bank. It avoided 5,576 of 6,656 full evaluations on the archive. Resuming the backward pass costs 28,196 candidate block visits against 47,616 direct. Repeated restarts cost 50,464. These are work counts. [Costs and assumptions](reports/selection-cost.md) · [Lean statements and numerical scope](cutoff/README.md) · [Independent replay](reviews/angle-lean/review.md)

## 2. What governs the price of one weight used twice?

For $C_i=AB_i$ of operator norm at most one, round in range on the ternary grid, preserve the scalar and product means within each design, and supply real coordinate maps for free. A joint sender sees both inputs. Under these assumptions the two individual nuclear floors are simultaneously attainable **exactly when $C_1C_1^\top$ and $C_2C_2^\top$ commute**. For common reducing planes with one active line per product and a commuting remainder, principal angles and singular amplitudes give the exact expected frontier at all budgets. With retuning, one paid bit mixes neighboring designs. Deterministic optima between the identified contacts remain open in general.

[Shared-factor article](papers/shared.md) · [Updated guide to OP4](reports/op4.md) · [Arbitrary amplitudes](axes/weighted-global/README.md) and [audit](reviews/weighted-global/review.md)

**Independence changes what added width can buy.** Hold the actual factors fixed, allowing only zero padding and the stated coordinate changes. On one rank-14 example at the second floor, pairwise independence attains the optimal first error at 980 bits. Requiring independence in triples leaves a gap of order $k^{-1/2}$ at width $k$. Requiring it in fours leaves a positive gap even in the limit. Every scalar field is charged. In general, with pairwise independence, one sufficient width for the exact orientation program at every budget scales as $O(\sigma^{-1/2})$ at fixed dimensions, for the least positive singular value across the individual products. A fixed-shape family forces this exponent. The constants can be enormous. This is an exactness result.

[How many channels does independence cost?](papers/dependence.md) and [article review](reviews/dependence-article/review.md) · [Pairwise upper bound](reviews/pair-width/review.md) · [Necessity](reviews/weak-pair/review.md) · [Triples and fours](reviews/padding-family/review.md) · [Mode and budget audit](reviews/mode-width/review.md)

**Stored W4A8 words have different rules.** Seven previously incomplete trained projection curves now supply 784,791 points in fresh runs. For 96 banks the two complete deterministic tables cover 29,974 separate and 29,650 fused choices. Fusion saves 4,137,984 activation bytes, with a positive first-error penalty at every jointly feasible ceiling. A [fixed library](fixed-menu/README.md) for future ceilings on those same batches has a sharp storage cost. At one extra unit of aggregate first squared error the separate stack needs 247 complete configurations for hard service and 17 for expected service, each measured against its own unrestricted optimum. These results price isolated projection errors and charge complete configurations. [Exact curves and costs](frontier/README.md) · [Query both tables](frontier/lookup.py) · [Table audit](reviews/lookup/review.md) · [Library audit](reviews/fixed-menu/review.md)

A second obstruction goes beyond shared axes. With one transmitted bit, [no predetermined finite moment order](../tc-overnight/shared/theory/one-bit-moments.md) plus the indicated spectral data always determines the optimum. Examples also cover [correlated rounding](coupling/relaxation.md), a [charged vector decoder](cover/decoder.md) and [nested lattices](lattices/menus.md). The full [Sao et al. OP4](https://arxiv.org/html/2609.05641v1#S10) and **GaugeFloors** remain open, including a unified treatment of clipping, dependence, paid transforms and reuse with unseen requests.

## 3. What must calibration remember or compute?

For two fixed activation banks, disjoint 64-output tiles and additive squared loss, retain both baseline losses and the signed effect of each weight switch. The result prices every mask exactly. The size test passed on 96 of 96 Qwen banks. Cross-output terms can break the method.

* At 4,864 outputs and inner width 896, a priced witness can require 76,622 bits over finite BF16 inputs. A payload of 83,792 suffices for every mask loss. The lower example uses extreme exponents.
* On one constructed moderate-scale bank, given the weights and encoded activations, **15,928 bits** are necessary and sufficient for a priced witness at every rational budget, and 15,559 for price alone. The newest [choice-only bound](interfaces/thresholds/README.md) is **9,068 to 15,717** bits. This improves the earlier lower bound of 8,358 in the frozen [calibration article](reports/calibration.md). [Count audit](reviews/gap-count/review.md)
* In a model buying independent nonnegative loss cells, an exact optimizer needs at least 71,135 of 76,032 cells on the fixed trained inputs. The [online rule](cell-access/README.md) paid 71,555 and recovered all 540 knots. [Wider activation menu](cell-menu/README.md) · [Cell audit](reviews/cell-price/review.md)

**C** has an exact retained-information result. Computing the losses, verifying them and finding a winning mask remain separate charges. A resident product repair saved 8.25%, and a direct solver can use it too. A cheaper complete calibration than the strongest matched direct method remains open. **C4** has a matching lower bound and an attaining transformation for every nonempty finite scalar book pair, including zero sides and deterministic ties. Positive diagonal changes need more information. [Scalar proof](../tc-overnight/c4/C4-any-finite-books.md) · [Vector extension and boundary](reviews/vector/review.md)

## Recommended editorial decision

Keep the PR in draft. Put the sharp diagnostic limits, the geometry and independence of factor reuse, and the information bounds first. Retain the affine result as the answer to its own criterion. The [criterion assessment](reports/closure.md) and [scope audit](reviews/closure-scope/review.md) separate conditional answers to T and C and a scalar answer to C4 from the broader research questions. The new internal checks are evidence for outside scrutiny. Formal resolution still requires a review from outside the result's authors and a maintainer decision adopted in the catalog. No such action is recorded here.

Earlier articles and first versions remain intact for reproducibility. Where an earlier snapshot says a check was pending, use the linked later review against its named revision. Useful next tests are prospective direction coverage with real backward costs, calibration against a matched optimized solver, and a charged representation fixed before new activation batches arrive.
