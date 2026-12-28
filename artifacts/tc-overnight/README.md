# Sufficient Work · T and C overnight handoff

23–24 December 2026 · [Evidence before publication](https://github.com/robbiemu/sufficient-work/tree/d9efc247d2493408c8025318381a8fe67c86255a/artifacts/tc-overnight) · [Packaging notes](verification.md#publication-on-25-december)

**The strongest result is a limit on whole classes of proposed solutions to the shared-factor problem.** Even with one transmitted bit, a fixed ternary grid and true minima, no fixed order of ordinary joint moments plus the listed marginal laws and singular spectra determines the optimum on every source. With real decoder books, one can instead prescribe exactly which feasible budgets have no minimizer, even when a joint sender can randomize and optimize all bit splits. [Worked examples and proofs](reports/counterexamples.md)

**On the measured tasks, one prospective ranking check saved work.** A different audit predicted centered update agreement but took longer than direct scoring. The shared-weight experiment gave a sharp answer at every budget for all 168 tiled W4A8 projections. Neither full published question is closed.

[Verification record](verification.md) · [How to replay](replay.md) · [T, C, C4 and GaugeFloors](reports/closure.md) · [Synthesis audit](reviews/synthesis/review.md) · [Review guide](reviews/README.md) · [Charges and safeguards](reports/resources.md) · [Chronology](plans/ledger.md) · [Earlier T and C work](../tc-decision-sprint/README.md) · [File digests](SHA256SUMS)

## Targets for outside review

The four result records below identify the exact claims and evidence. Use the indicated criterion revision for a review. The [assessment](reports/closure.md) and earlier logs describe the research cutoff on 24 December. The records were added on 25 December. All four questions remain open on the map.

| Question | Result | Criterion revision |
| --- | --- | --- |
| T | [Affine cutoff decisions](../../records/61acb62a-c45b-49d2-89b0-60123d6ac48a.md) | [b5b93d2d](../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) |
| C | [Two-loss calibration sketch](../../records/631be862-18a4-407e-aa31-545b3c886c56.md) | [6a4393e6](../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) |
| C4 | [Finite scalar books](../../records/07691b9e-45c7-4d84-a774-78454dcf3d62.md) | [c6996cc8](../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md) |
| GF | [Limits of universal formulas](../../records/1a48d32c-1c2b-4bf6-a09b-3b5f8c299911.md) | [0585605a](../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) |

The [earlier T and C package](../tc-decision-sprint/README.md) contains six additional result records. The new C4 statement extends the earlier book assumptions. GaugeFloors remains partial.

## 1. Selection before expensive scoring

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks when output-layer gradients reproduce rankings or update directions, how information is transmitted through a model, and when agreement should emerge. We froze Qwen2.5-0.5B base, next-token loss, 64 candidate examples per subject, a top 16, numerical conventions and [decision targets](plans/training.md). Five MMLU subjects were for development. A saved random split used 26 for audit and 26 further subjects for evaluation. These were unseen by the primary diagnostic design. Pretraining exposure is unknown.

| Question on the 26 final subjects | What the diagnostic did | What full measurement showed |
|---|---|---|
| Whole-order Kendall $\tau\ge1/2$ | A uniform 32-candidate pilot released 19 rankings and fell back on seven. Zero wrong assurances. | 26 met the target. **Zero** entire orders were identical. |
| At least 12 common winners | A separate stratified 10+22 check released 14, fell back on 12 and gave zero wrong assurances. It requires the provisional head order. | 25 met the target. Nine sets were identical. |
| Centered full-update cosine at least 0.80 | The prespecified bank audit authorized all 26. Zero observed wrong assurances. | 26 met the target for one query. A four-query stress control met it on 25. |

The 32-candidate rule requires at most 48 pair disagreements in the sample. For a fixed bad panel the probability of authorizing it is at most 0.049743 rounded up. That is a bound over a random pilot, not a conditional error rate among authorizations. Direct scoring needs 1,664 full candidates. Including probes and fallback the policy needs 1,056 full and 608 remaining head candidates, plus the same 26 full queries. The single-query panels test coverage better than rejection of bad rankings. [Detailed results, failures and layer analysis](reports/selection.md)

* **Measured time.** Two rotations on eight **audit** subjects took 792.124 s against 978.364 s direct for the resident scoring requests, a 19.04% reduction. Direct head-only was faster at 366.848 s without the assurance. The separate multi-endpoint bank audit plus final head scoring cost 5,522.304 s versus 3,179.048 s direct over all 52 on charged traces. The [timing report](reports/timing.md) separates startup, comparisons, interruptions and evidence collection. No final-bank standalone speedup was measured.
* **Boundary.** On [computer security](reports/four.md) the four-query Kendall value was 0.67659, while the centered cosine was 0.642831. A good order can be a poor update. The [diagnostics for directions](reports/directions.md) need explicit side bounds or paid prior information. On a separate [grid of 65 mixtures of two batch losses](reports/mixture.md), an exact structural check approved full order on 12/26 and direction on 22/26 final subjects, with zero wrong approvals. Four directions were reversed. The paid endpoint gradients erased the time advantage.
* **Stress test after the primary study.** On the stored score functions, 23 subjects met the target along all four [rays](reports/paths.md), but only 16 for **every mixture**. Seven additional failures lay off the tested rays. The [simplex diagnostic](reports/simplex.md) authorized just three across the whole region, all after 60 probes. It saved 12 candidate evaluations total. Numerical and truncation issues on one panel, one unresolved intermediate prefix, and unverified update transfers are retained in the reports. These follow-ups reuse measured subjects.
* **Project T separately.** The [strict cutoff result](reports/cutoff.md) needs at most seven exact probes of a **prepared affine bank** of 64 rows per request. Pay acquisition, sorting, verification and output. It says nothing by itself about near-equal rankings on a new checkpoint.

## 2. One stored weight serving two input populations

The [predeclared study](plans/shared.md) fixes two disjoint 32-column calibration populations, seven projections in each of 24 blocks and the original BF16 target products. Use separate binary16 scales, W4 codes $-7,\ldots,7$, A8 codes $-127,\ldots,127$, nearest-even saturated rounding, a weight maximum divided by 7 or 8 and an activation maximum divided by 127. Share one weight recipe per 64-output group across both products. Keep all transforms fixed to the identity. The weight payload for $m$ outputs of width $k$ is $m(4k+16)$ bits and each input column costs $8k+16$ bits. No bias change or propagation through later layers is counted.

Before fitting, check disjoint additive groups and at most 16 binary choices. This is natural for the narrow attention projections and the maps back to the residual stream. **120/168** passed the size guarantee. The other 48 also completed. Exact integer loss tables and dominance pruning return infeasibility or a minimizing mask with a matching lower bound. In expectation one may interpolate neighboring supported masks. That policy can exceed a hard per-draw budget.

| Result | Evidence and limitation |
|---|---|
| [Every tiled budget](reports/shared.md) | All 168 deterministic and expected curves. The deterministic curves contain 540 points. A weighted-sum search alone misses 158 on 37 projections. |
| [Finer row decisions](reports/midpoint.md) | All 168 expected curves and 161 complete deterministic curves. Seven deterministic searches stopped. A later proof tree certified **all six specified requests on every projection**, including the previously unresolved midpoint at index 158. This supersedes the earlier bracket at that point only. |
| [Calibration storage](reports/calibration.md) | 115,420 bytes reproduce both losses of every mask versus 23,199,744 distinct BF16 input bytes on 96 banks. The shape test passed 96/96. Fitting still evaluates both recipes. |
| [Independent input clipping](reports/private.md) and [fusion](reports/fusion.md) | All 96 bank curves are available. Sharing input words across consumers saved 4,137,984 bytes, increasing the first optimum by at least 20.964459 at every common feasible **global** budget. At the specified hard midpoint the increase was about 34.993496. The two full global deterministic enumerations stopped after 90 banks. Separate bounds prove the comparison. |
| [Transforms](reports/shear.md) and [rate](reports/transfer.md) | A checked rank-one family can implement every tiled choice in the tested setting. A specific packet format preserves every optimal value at 3.50 bits per weight plus scales. These results have different assumptions and do not imply cheaper inference. |

## 3. The precise negative result

[Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) asks for sharp invariants across several finite-rate mechanisms. In the [scalar example](shared/theory/one-bit-moments.md), the right extra information is the average weight magnitude on draws requiring a sign reversal. At the same smallest feasible second budget $11/448$, two laws with moments through degree three matched have first minima $477/3584$ and $479/3584$. For every chosen finite order, another pair of laws can match all moments of the matrix entries through that order and still have different minima. The source may need more atoms. It also shows exactly how joint access changes the curve. [Independent review](reviews/one-moment/review.md)

With unbounded real words, [three-bit positive examples](reports/bit-budgets.md) lose attainment for an interval. The [fixed-dimensional construction](shared/theory/forced-budgets.md) can lose it at any prescribed finite set of points inside $(0,1/2)$. [Matching more statistics](shared/theory/moment-budgets.md) retains this freedom and gives different actual minima on a common bounded alphabet. A [specified grid on 35 atoms](reviews/moment/review.md#supplemental-two-law-example-with-a-specified-grid) has a [separately checked strict separation](reviews/gridcheck/review.md) at $9/50$. Its 176 bits per decoder entry make it a proof example. This excludes an always-attaining construction in the indicated unbounded model and a distribution-free fixed-order moment formula on the indicated grids. It leaves room for sharper invariants and efficient solutions on narrower classes.

For positive results see the [matrix thresholds](reports/matrix.md), [routing and assembly tests](reports/routing.md), [simultaneous nuclear floors](shared/theory/nuclear-axes.md) and [finite correlated rounding](shared/theory/shared-correlated.md). For the smallest formal examples see [the proof guide](replay.md#what-was-checked-in-lean).

## What to do next

The [closure packet](reports/closure.md) distinguishes the three conditional project results from the still-open broader GaugeFloors criterion. Outside-author review and a maintainer decision remain required. These local audits do not supply either. For T the decisive next test is a new preregistered task and checkpoint bank containing real failures, with a prospective centered-direction test priced against direct scoring. For the shared factor, test which *conditional* alignment statistics suffice with several interacting columns at fixed rate. A separate engineering goal is to close the seven row staircases without relaxing the original memory budget.

All model work ended before the user cutoff. The isolated overnight Spark scratch was removed after verification. The CLI checkout, earlier results and inference services were preserved. The research sprint ended before publication. No outside review or editorial adoption is claimed.
