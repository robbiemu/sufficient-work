# What happened to four-bit layer error?

**A frozen mask helped on two of three supplied tables at one Qwen4 site.** With both operands coded, the 512-sign masks on Walsh and the Paley product passed the cost, error and tail criteria on six held-out domains each. The mixed table passed the same peak certificate and failed the comparative error criteria in **every** domain. That split repeated on three new file types after the masks were frozen. The original 128-sign activation policy and its routed variant also had failures.

This addresses [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) for specified settings. [H1](README.md) asks what can be guaranteed about the peak for a known bank. A useful mask for one question can perform poorly on the other.

## What was frozen, and when?

We ran the causal prefix of [Qwen4-35B-A3B](https://huggingface.co/Qwen/Qwen4-35B-A3B/tree/c93e56b88723044caa5fb44d752795e41f7a0cc8) in FP32 from the BF16 checkpoint. Each parent gives one unpadded 60-token window. Score zero-based positions 48–59. The shared down projection sees the 512 outputs of SiLU(gate) times up. We measured its 2,048 outputs **before** the shared expert's output gate, routed sum and residual. The [routed test](#what-happened-after-routing) scores a different output.

| Stage, in order | Parents | Scored positions | Intended use |
| --- | ---: | ---: | --- |
| [Calibration](plan.md) | 48 | 576 | 16 each of AG News items, CPython documentation and C files |
| [First test](evidence/audit.json) | 432 | 5,184 | 144 more of each, activation-only and later routed checks |
| [Both operands](followup.md) | 384 | 4,608 | 128 new news items, CPython documents and Git C files each |
| [File-type prediction](shift.md) | 384 | 4,608 | 128 Git manuals, CPython test scripts and CPython headers each |

The [prefix replay](evidence/prefixaudit.json) and [last replay](evidence/shiftaudit.json) independently selected and tokenized the windows. They found 1,248 distinct parent IDs, normalized inputs and window hashes, with no common 16-token span **between** windows. They reproduced the scored hidden states, shared activations, top-eight membership and normalized weights exactly in this environment. The same underlying PyTorch reference kernels are used. An alternative recurrent calculation on the first four windows of each capture gave relative shared-input differences below $3.21\times10^{-7}$ and the same selected experts. Router probability gaps can be as small as $9.31\times10^{-9}$. Changing precision or kernels could change routing.

The first test motivated a different proposal **and** a different quantization task. The two later panels use that proposal unchanged. We stated a two-table prediction after seeing the first both-operand results, before selecting the last windows. The local plans have no independent timestamp. Related archives can contain similar material, and nothing here certifies exclusion from model training or earlier non-Qwen4 studies.

## Same grid and cost rules for both selectors

For each rotated group, store the step in FP32 as its absolute peak times the FP32 value of $0.9/7$. Use nearest-even rounding to signed codes clipped to $[-7,7]$ and reconstruct in binary64. A zero group stays zero. [The grid implementation](../../scripts/replay_hadamard_practical.py) handles the small-scale edge cases. A4 codes only the activation, reverses the rotation and uses uncoded weights. W4A4 codes the activation and the corresponding transformed weight vectors and takes their dot products. Compare with the uncoded output evaluated in binary64 on the same captured inputs and weights.

The following gates apply **separately per domain**. SSE is the sum of squared output differences. NMSE divides total SSE by total reference output energy. Token p99 is the nearest-rank 99th percentile of individual squared errors divided by the corresponding token's reference energy.

* Require NMSE at most 1.5%, p99 at most 2%, and at most 0.1% of tokens above 3%.
* Against plain rotation and **every** cost-matched winner, allow at most 1% extra SSE and 2% extra p99. At most 5% of parents may suffer over 10% extra SSE. The shared W4A4 test also requires strictly lower SSE than plain.
* Require a passing calibration peak audit and a cost no greater than the upper search median. Search minimizes calibration output SSE over all pluses and $k$ random masks. The [nine seeds](heldout_check.py) range from 104729 to 308081. Measure fresh construction, scoring all candidates and checking the winner in alternating order on one pinned Spark CPU core. Retain both adjacent budgets around the deterministic cost. Keep repeated and failing winners. The budget is per calibration, excluding common input capture and pilot work to locate the comparison budgets.

## Spend the repair budget before a failure

In [the known-bank test](README.md#one-token-is-enough), an intentionally difficult table made the selector repair six activations. On ordinary tables, all positive signs already passed. What if we explicitly ask the same [coordinate rule](fallback.md) to protect six representative rows on every table?

[Choose](seeded.py) calibration activations 0, 96, 192, 288, 384 and 480. These are two per domain, using the natural budget $\lceil2624/512\rceil=6$. Choose signs on the six with the full bank's scale. Check all 576 activations and 2,048 weights. All three tables passed on the first proposal. Freeze **one** mask per table for both operands, one 512-wide group per vector. Use no labels or search over the six positions.

### Measured costs

Times in milliseconds are warm medians. Each search includes plain and the specified number of additional draws. Deterministic selection includes packed verification. The controls get the less expensive dense certificate. Both pay for applying and scoring the trial masks. The uncoded reference took 19.35–19.61 ms once per table.

| Saved choices | Plain | Search 7 | Six rows paired with 7 | Six rows paired with 8 | Search 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Walsh](evidence/walsh-fit.json) | 74.25 | 392.05 | 397.53 | 396.43 | 438.76 |
| [Paley](evidence/paley-fit.json) | 74.62 | 393.62 | 398.73 | 398.20 | 440.01 |
| [Mixed](evidence/mixed-fit.json) | 74.14 | 388.76 | 396.45 | 395.72 | 434.51 |

One protocol deviation concerns the starting draw count. The [plan](followup.md) said to start at one. The code used a two-draw pilot to estimate the crossover and measured paired budgets seven and eight directly, with one as a lower bound. The single draw at seed 104729 is a descriptive control. No full curve starting at one was measured. Both adjacent budgets bracketed the deterministic medians on every table, using calibration timings alone.

### Frozen test and subsequent prediction

Each entry below gives **total SSE divided by plain SSE**. Smaller is better. A comparison with plain alone would have declared success for all three tables.

| Held-out material | Walsh | Paley | Mixed | Failed mixed comparisons out of 18 |
| --- | ---: | ---: | ---: | ---: |
| News | 0.69313 | 0.78525 | 0.96554 | 11 |
| CPython documentation | 0.71008 | 0.80489 | 0.95780 | 8 |
| Git C | 0.71488 | 0.81017 | 0.94432 | 6 |
| Git manuals | 0.70312 | 0.80242 | 0.97086 | 8 |
| Python test files | 0.70978 | 0.80264 | 0.95341 | 7 |
| C headers | 0.72607 | 0.81920 | 0.95245 | 3 |

All absolute gates passed. The maxima below are taken separately across the six domains or their matched searches. The last three columns compare with the budgeted search winners.

| Mask | Max NMSE | Max p99 | Max token | Worst SSE ratio | Worst p99 ratio | Most parents over 10% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Walsh | 0.7052% | 0.8766% | 1.0147% | 0.98478 | 1.00956 | 1 / 128 |
| Paley | 0.7105% | 0.8613% | 1.0952% | 0.98466 | 0.96893 | 0 / 128 |
| Mixed | 0.7587% | 0.8964% | 0.9855% | 1.07707 | 1.03734 | 31 / 128 |

* **Walsh and Paley.** All 12 table and domain combinations passed all gates. Their total SSE was 18.1–30.7% lower than plain and below every matched winner's on all 216 labeled comparisons. On headers, Walsh p99 exceeded two matched labels within the 2% allowance. The counts share inputs, nested draws and winners. The 18 search labels per table correspond to 12 distinct masks for Walsh, 9 for Paley and 10 for mixed.
* **Mixed.** Across the six cells 43 comparisons failed at least one gate. On Git manuals, seed 308081 chose the same fifth draw at both budgets. The six-row choice cost 7.71% extra SSE and 3.35% extra p99 against it. Of 128 parents, 31 lost over 10%, with at most six allowed. The all-table claim fails.
* **Peak transfer.** At the calibration limit of 5.5672, no new activation violated the peak bound on any table. The worst was 3.6220. All three tables thus looked safe by the peak measure alone.

The [first W4A4 audit](evidence/seedaudit.json) and [prediction audit](evidence/shiftaudit.json) each checked 179,712 token and mask scores across the three tables. Rerun [the aggregator](full_product_check.py) with and without `--shift` to see the individual failures, absolute scores, frozen-mask accounting and the two different verdicts.

### How widely did the gains extend?

In a [post hoc check suggested in review](https://github.com/robbiemu/sufficient-work/pull/21#issuecomment-7892361455), we summed the squared output errors over the 12 scored positions of each news item or file. **Walsh and Paley each beat plain rotation on all 768 parents.** Even the smallest parent savings were 19.36% for Walsh and 9.85% for Paley. Some individual positions still got worse.

| Frozen mask | Parents beating plain | Positions beating plain | Domain SSE savings vs plain | Domain SSE savings vs best matched search |
| --- | ---: | ---: | ---: | ---: |
| Walsh | 768 / 768 | 9,202 / 9,216 | 27.39–30.69% | 1.52–5.84% |
| Paley | 768 / 768 | 9,064 / 9,216 | 18.08–21.47% | 1.53–3.18% |
| Mixed | 694 / 768 | 6,407 / 9,216 | 2.91–5.57% | −7.71% to −4.00% |

Each win requires strictly lower SSE. Savings are $100(1-\mathrm{SSE}_{\rm frozen}/\mathrm{SSE}_{\rm comparison})$ percent. The ranges span the six domain totals. For the last column, take the **lowest held-out SSE** among the 18 calibration winners for that table and domain (nine seeds at seven and eight draws). This gives search the benefit of hindsight. A new deployment would have to choose without those held-out scores. The separate single draw is excluded.

The advantage over competitive search is much smaller than the advantage over plain rotation. Mixed reverses direction against that stronger comparison in all six domains. The tables share the same 768 parents, with 12 correlated positions per parent. The [replay](verify.py) checks these summaries separately from the original pass criteria. The masks, budgets and verdicts are unchanged.

## What failed on the original activation-only task?

The [original policy](heldout.py) fits one dyadic Walsh mask across 2,304 groups of width 128. It beat plain SSE on all three shared-expert domains. NMSE was 0.2911% on news, 0.2875% on documentation and 0.2838% on C. The worst token was below 0.44%. Warm median cost was 75.6 ms versus 27.68 ms for plain, 52.50 ms for search with one draw and 77.20 ms with two.

One of 57 comparisons failed. On news, against the two-draw winner for seed 282661, SSE rose **2.655%** and p99 rose **2.220%**. Six of 144 parents exceeded 10% extra error. The parent count passed. Both SSE and p99 missed their limits. The [saved fit](evidence/fit.json) and [replay](evidence/audit.json) preserve the failure. The later 512-wide task also changed the grouping, operands, selector and test parents, so the two experiments cannot isolate the effect of any single change.

## What happened after routing?

On the same first 432 evaluation parents, measure just the sum of eight down projections times the actual fixed router coefficients. Omit the unquantized shared contribution and residual. Keep the same routes and prefix inputs for the two sets of weights and use each setting's own unquantized reference. [Protocol](mixture.md) · [BF16 replay](evidence/audit-bf16.json) · [Reconstructed FP8 replay](evidence/audit-fp8.json)

**Repairing peaks.** Use the [18 changed expert and table pairs](README.md#where-real-weights-needed-new-signs) from H1 without refitting. Code both operands in groups of 512. The individual expert's unweighted SSE fell for five of nine BF16 repairs and three of nine reconstructed FP8 repairs. For expert 29 the repair lowered peak in both settings, yet relative local SSE fell 0.99% in BF16 and rose 1.59% in reconstructed FP8. In every table, domain and weight combination, the weighted routed sum's SSE moved by less than 0.14% from plain. This is descriptive, with one mask per expert and no budget-matched quality claim.

**One A4 mask for all experts.** Fit the dyadic 128-sign policy to all 18,432 activation groups from 4,608 calibration routes in each setting. Score the actual routed sum when choosing search winners. Charge every candidate and the winner's peak check.

| Weights | Plain ms | Search 1 ms | Dyadic ms, both pairings | Search 2 ms | Documentation SSE / plain | Documentation p99 / plain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BF16 | 416.6 | 786.3 | 838.7–840.1 | 1,158.6 | 0.99804 | 1.03786 |
| Reconstructed FP8 | 412.4 | 780.3 | 825.1–826.5 | 1,148.8 | 1.00792 | 1.05313 |

All absolute gates passed and the maximum token error was below 0.95%. Both settings **failed on documentation p99** against plain and the 16 search labels choosing plain. The BF16 row illustrates the risk of checking only total SSE. The remaining two domains passed. [Recompute the comparisons](mixture_check.py).

The strongest repeatable finding here is for frozen Walsh and Paley masks at the shared projection with the stated group size and both operands coded. We have no end-to-end model quality, native low-bit execution, attention result or inference speed measurement.
