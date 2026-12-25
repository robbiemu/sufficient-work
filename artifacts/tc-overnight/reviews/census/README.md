# Independent check of the shared quantization census

**Verdict.** The saved integer costs support the tiled result and the reported budget comparisons for the [registered trial](../../plans/shared.md). This addresses a restricted case of [question revision 0585605a](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It leaves the full finite-rate converse open. The two choices use fixed identity transforms, one shared weight encoding and two fixed groups of 32 columns. The same groups recur throughout. Treat the projections as a census of this checkpoint and calibration, with no inference about independent tasks, future prompts, end-to-end accuracy or inference speed.

## Reproduce

From the repository root with Python 3.11, run the following. The review used 3.11.15 and the standard library. Both diffs were empty.

```sh
cd artifacts/tc-overnight
python3.11 -B shared/census.py | diff - reports/census.json
python3.11 -B reviews/census/check.py | diff - reviews/census/check.json
python3.11 -B shared/budget.py 11 middle
```

[check.py](check.py) pins the plan, census, query program, report, capture receipt and all three measurement logs by SHA-256. The logs bind each compressed table. The census also checks the measurement source hashes, reservations, capture references, payload sizes, deterministic tile masks and expected-curve digests. I read the capture, arithmetic, measurement and solver code. I did not load weights or activations, rerun the host measurements or reconstruct the large deterministic row staircases. The numerical conclusions below are conditional on the saved costs.

## Coverage and optimality

All 168 positions cover the 24 blocks and seven families in the registered order. The 120 with at most 16 tiles have 2 or 14 tiles. Another 48 have 76 tiles. Every deterministic tile search finished. There are 214 tiles with opposing preferences across 79 projections. The other 89 projections can attain both task floors simultaneously.

The independent check sums both recipes by contiguous groups of 64 rows, fixes dominated choices and compares every remaining complete assignment by pairwise dominance. It uses no production solver for those decisions. It compares all chords through pairs of nondominated points. Across 540 deterministic points there are 382 exposed vertices and **158 strictly unsupported points on 37 projections**. Each unsupported point lies strictly above a feasible two-point mixture. Counting points beyond the vertex count alone would also include collinear ties. None occurred. The check also reproduced all six tile probes per projection and checked physical-unit CLI answers and masks.

The row logs report 161 completed deterministic curves. I verified the probes against complete enumeration on positions 0, 1, 2, 8, 37 and 79, which have at most five crossed rows. On every completed table I checked the expected probes by minimizing the weighted loss rowwise at the supporting slope, and the deterministic baseline probes by directly testing the task-1 floor. Large deterministic interior values and counts retain their status as logged measurements. At position 37 the default row query correctly returns bounds for an unmaterialized interior optimum even though the original search completed.

Positions 123, 138, 144, 151, 158, 165 and 166 stopped before the next row expansion. Each proposed total exceeds 50,000,000 while the space guard allows the step. [check.json](check.json) lists the position, charged work and proposed work in that order. No capped row search was extended. These stops leave the full deterministic frontier unknown. A budget strictly below the task-2 floor is separately certifiable as infeasible.

## Fair baselines

For each projection, set the task-2 bound to the named global recipe's own task-2 loss. Minimize task-1 loss under that same bound. The stronger comparator takes the lowest task-1 loss among the two **feasible uniform** choices. Both recipes have the same logical W4A8 payload. Gains are one minus the ratio of task-1 losses. The medians include ties, with equal weight per projection. Counts are strict improvements.

| Policy and budget | Against named recipe | Median gain | Against best feasible uniform | Median gain |
|---|---:|---:|---:|---:|
| Tile, AbsMax | 165/168 | 23.010% | 124/168 | 1.927% |
| Tile, clipped | 123/168 | 2.112% | 121/168 | 1.943% |
| Completed row, AbsMax | 161/161 | 58.957% | 161/161 | 48.915% |
| Completed row, clipped | 161/161 | 48.969% | 161/161 | 48.915% |

Uniform clipping already improves on AbsMax within its bound on 158/168 projections. The unconstrained tiled task-1 floor is feasible at 167 AbsMax budgets and 164 clipped budgets. All completed row searches attain their task-1 floor at both named budgets. Consequently the baseline gains mainly measure the choice of clipping recipe and granularity. Interior probes are more informative about actual tradeoffs.

## A boundary case

At position 9, layer 12 `v_proj`, the two nondominated masks give approximately (53.91277, 54.45795) and (51.48173, 54.51433) in (task 1, task 2) order. The first mask is AbsMax. At the midpoint bound 54.48614 only the first of these fits. A half-half mixture lowers expected task-1 loss to 52.69725 while overspending the task-2 bound half the time. The guarantee applies in expectation. The logical payload counts omit any stored randomization policy.

At position 11, layer 12 `gate_proj`, the exact midpoint query returns mask `bf2b6fffffeffffc79f` and task-1 loss approximately 1228.46125. The check also queries the second deterministic breakpoint, which is unsupported, and one exact table tick below it. The optimal deterministic loss changes at that breakpoint.

## Timing and accounting

The controls on the 120 small projections used the same cost tables as the tiled solver. The logs charge 2,359,560 prefix-tree states for 1,179,840 complete assignments. Across these controls the exhaustive routine took 1.716136 s and the deterministic merge took 0.000711 s. These are internal phases. Grouping, reduction and baseline evaluation took 0.020228 s, with further expected-curve, query, witness and check costs. The merge timer includes pruning. There is no separate pruning time or isolated end-to-end baseline time.

Across all 168 projections the reported 329.578 s sums per-projection wall intervals. Capture (24.682 s) and three setups (1.935 s combined) are separate. Wall intervals include reading, cost construction (45.045 s), both solvers and controls (275.519 s), saving and verification, plus overhead. The 12.347 s AbsMax and 12.514 s clipped timers are incremental parts of cost construction. They share target construction (18.363 s) and activation preparation (0.501 s). Quantization of inputs repeats per projection, even where the 96 captured banks are reused. The compressed tables total 19,569,236 bytes. Process peak RSS readings, frontier point ceilings, logical encoded bits and archive bytes describe different quantities.

