# One W4A8 weight matrix, two product-error budgets

**Result.** All 168 projections admit exact deterministic answers at **every** second-product budget for the [registered tiled policy](../plans/shared.md). All 168 also have exact expected-loss curves for both policies. There were 161 complete deterministic row searches. Seven row searches stopped. Their endpoint certificates still give exact optima at the two named baseline budgets. For each other feasible budget the last prefix that fits that budget is within **0.58%** of optimum on each of those seven, with a matching lower bound only where the brackets close or the [exchange test](../shared/theory/rates.md) certifies the prefix.

[Contract and proof](../shared/solver.md) · [Executable budget queries](../shared/budget.py) · [Measurement report](census.json) · [Independent computation](../reviews/census/README.md) · [Post-study bounds](rates.json)

## What can be decided before running it

Count the outputs. For at most 1,024 rows, 64 outputs per group give at most 16 binary choices. This precheck plus the fixed quantizer, separable groups and additive objective guarantee completion within the declared state allowances. Hardware time, capture and memory for raw inputs remain separate. In this checkpoint the attention maps and the map back to the residual stream have 128 or 896 outputs, even when the input dimension is 4,864. This explains **120/168** qualifying cases. The 48 feed-forward expansions have 4,864 outputs or 76 groups each. Their successful runs are additional observations.

The [capture](../shared/tables/capture.json) used the original BF16 weights of Qwen2.5-0.5B and FP32 forward inputs rounded once to BF16. The two 32-column products use answer-cue activations from separate, prespecified sets of eight MMLU validation subjects. All 24 blocks and seven projection families were fixed in advance. Groups and prompts recur across projections. This is one model census, with no sampling claim for future traffic. We measured isolated products against their unquantized BF16 targets. Neither later-layer error propagation nor fine-tuning or inference quality was measured.

Each family has 24 instances. A conflict means at least one group has opposing strict recipe preferences. The final column counts complete deterministic row searches. No denominator conditions on completion except where stated.

| Map | Output × input | Pass size check | Tile conflicts | Max crossed tiles | Largest tile curve | Row conflicts | Row complete |
|---|---:|---:|---:|---:|---:|---:|---:|
| Query | 896 × 896 | 24 | 10 | 2 | 3 | 23 | 24 |
| Key | 128 × 896 | 24 | 3 | 1 | 2 | 23 | 24 |
| Value | 128 × 896 | 24 | 3 | 1 | 2 | 23 | 24 |
| Attention output | 896 × 896 | 24 | 11 | 4 | 12 | 24 | 24 |
| Gate | 4,864 × 896 | 0 | 24 | 7 | 18 | 24 | 19 |
| Up | 4,864 × 896 | 0 | 21 | 10 | 31 | 24 | 22 |
| Down | 896 × 4,864 | 24 | 7 | 2 | 4 | 24 | 24 |
| **All** | | **120** | **79** | **10** | **31** | **165** | **161** |

Across all tiled curves 214 groups have genuine conflicts. On 89 projections the two minima can be attained simultaneously. On 79, the middle budget strictly separates the two loss contracts. Independent enumeration after dominance reduction checked 2,475 complete assignments and all 540 deterministic Pareto points. Of these, 382 are exposed vertices and 158 are strictly above a chord on 37 projections. Thus searching only by a weighted sum would miss valid deterministic optima. There were no identical cost pairs for the two recipes on an individual measured row and no all-zero weight rows. Every baseline budget was feasible. All 168 tests one table tick below the feasibility threshold failed as required for each policy.

## Compare like with like

For each projection and named recipe, give the solver exactly the recipe's second loss as a budget. Compare the solver's first loss to (i) that recipe, then (ii) the lower first loss among the **feasible** uniform recipes. Gains are one minus the loss ratio, computed per projection before taking the median. A zero counts. Row figures here include all seven capped cases by [independent group minima](../shared/theory/rates.md). The post-study tiled baseline fields in [rates.json](rates.json) are conditional on reaching the first-loss floor. The tiled table here uses all 168 from [the full comparison](../reviews/census/check.json). The [initial row comparison](../reviews/census/README.md) had used only the 161 completed curves.

| Policy and second budget | Better than named | Median gain | Better than best feasible uniform | Median gain |
|---|---:|---:|---:|---:|
| Tile at AbsMax | 165/168 | 23.010% | 124/168 | 1.927% |
| Tile at clipped | 123/168 | 2.112% | 121/168 | 1.943% |
| Row at AbsMax | 168/168 | 58.996% | 168/168 | 48.951% |
| Row at clipped | 168/168 | 48.985% | 168/168 | 48.951% |

The globally clipped recipe itself beats AbsMax within the AbsMax budget on 158 of 168. The tiled task-one minimum fits 167 of those budgets and 164 of the clipped budgets. The row minimum fits all of both. Thus the large headline gains mostly reflect changing the allowed clipping granularity. Evaluating the **interior** of the curve is necessary to see the shared-weight tradeoff.

## Two queries that show the distinction

At position 9, block 12's value map, the two nondominated tile masks have losses about $(53.91277,54.45795)$ and $(51.48173,54.51433)$. The midpoint second budget 54.48614 permits only the former of these. A fair coin lowers the expected first error to 52.69725 but exceeds the realized second budget half the time. This map uses 460,800 shared weight bits and 459,776 input bits. The randomization policy, if retained, costs extra. At position 11 the second deterministic breakpoint is strictly unsupported. The [two-row calculation](../shared/solver.md#small-exact-conflict) explains why this is possible.

At position 158, block 22's gate map, 630 crossed rows exhausted the remaining search work before the next transition. At the midpoint budget about 966.73771 the optimum lies between 994.63495 and 994.66066 after rounding outward. The upper mask is attainable. The expected curve supplies the lower bound. The exact interior value is unresolved. The other row stops were blocks 17, 20, 21 and 23 on gate and blocks 19 and 23 on up. Every stop was a work-limit refusal, with the proposed memory count still fitting.

From `artifacts/tc-overnight` use Python 3.11 and the standard library. Results use exact fractions and hexadecimal masks. A rational budget is in squared-error units. `below` means one tick below the first feasible budget.

```sh
python3.11 -B shared/budget.py 9 middle
python3.11 -B shared/budget.py 9 middle --policy tile-mean
python3.11 -B shared/budget.py 9 below
python3.11 -B shared/budget.py 158 absmax --policy row
python3.11 -B shared/budget.py 158 middle --policy row
python3.11 -B shared/census.py | diff - reports/census.json
python3.11 -B reviews/census/check.py | diff - reviews/census/check.json
python3.11 -B shared/rates.py | diff - reports/rates.json
```

All tile masks and the row cost tables are stored. Large completed deterministic row curves are stored as reconstruction inputs, digests, size and probe logs. The default query reports a bracket for an unmaterialized interior. `--rebuild-row` requests a potentially expensive replay of a **previously completed** curve only. The independent check covered the baselines and six small full row curves. Large row interiors retain the status of logged measurements. No new attempt extended a capped run.

## Accounting

The [measurement](../shared/measure_shared.py) ran on one guarded CPU worker. Times are sums of logged intervals. Components within a row below overlap the enclosing total. Use them to understand where work went, not to add every row together.

| Stage | Seconds | Included work |
|---|---:|---|
| Capture | 24.682 | 3.833 setup including checks and model loading, 20.782 forward, 0.012 encoding and 0.055 verified storage |
| Table process setup | 1.935 | Three starts outside the projection intervals |
| All projection intervals | 329.578 | Reading, arithmetic, both policies and controls, validation, saving and other overhead |
| Exact table construction | 45.045 | Shared activations 0.501, common targets 18.363, AbsMax 12.347, clipped 12.514, metadata and normalization 0.968, other overhead |
| Both policy solvers and controls | 275.519 | Tiled 1.814 and row 273.454 plus wrapper work |
| Deterministic merges including pruning | 0.00150 tiled, 267.448 row | Includes capped attempts, separate pruning clock unavailable |
| Curve checks | 0.00310 tiled, 4.390 row | Ordering, hull and digest checks |
| Query and witness checks | 0.00269 + 0.01695 tiled, 0.00502 + 0.47858 row | Six registered budgets per policy after construction, with both contracts where available |
| Save and verify | 1.868 | Compressed cost archives and integrity checks |

On the 120 eligible maps the exhaustive control enumerated 1,179,840 assignments in 1.716 s on the same tables. The merge took 0.000711 s and grouping, reducing and evaluating baselines took 0.02023 s. Checking, the expected curve and querying still cost time. These are internal stages. The two fixed-recipe timers share target and activation processing, so they cannot establish an isolated end-to-end speedup. Across all projections the solver charged 1,464,996,100 visits including 2,359,560 control nodes, subject to **per-projection** limits. The largest complete row staircase had 94,049 points.

The compressed tables occupy 19,569,236 bytes. Capture peak RSS was 3,405,244 KiB and table-process peak RSS was 711,128 KiB. Logical payloads summed per projection were 1,436,172,288 weight bits and 126,001,152 activation bits. Four captured inputs per block supplied seven maps. Activation quantization was repeated per map and is charged that way. Archive size, deployment payload and search storage have different meanings. There is no inference benchmark here.

## Limits of settlement

The guarantee concerns a finite, precommitted menu for one shared projection. Activations cannot adapt their quantizer to the chosen mask. A freely mixed output metric breaks row additivity. The [wider theory](../shared/theory/gauge-frontier.md) treats other inner-basis choices and explains a possible failure of attainment. None of the measured comparisons solves the unrestricted finite-rate question over all encoders, all transformations and source distributions.
