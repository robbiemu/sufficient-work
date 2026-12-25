# What the diagnostic actually saved on the CPU worker

**The uniform pilot saved 186.240 seconds over 16 paired requests, a 19.04% reduction in resident request time.** These are two rotations over the same eight audit tasks. There are eight distinct decisions, five passing and three falling back. Every full and folded head score in the timing logs agrees with the canonical numerical scorer. The 26 held-out tasks have separate [quality and probe results](selection.md). Their elapsed time for the same standalone method was not measured.

[Order fixed before the audit](../plans/execution.md) · [Timed driver](../t/night_deploy.py) · [96 receipts](../t/timings/) · [Comparison](timing.json) · [Independent replay](../reviews/timing/review.md)

## The comparison

On each request compute one query and order 64 candidates by cosine, breaking ties by original ID. The uniform pilot scores a random 32 candidates with the full model, retaining their output-layer scores too. It accepts if at most 48 of their 496 pairs disagree. It finishes just the other 32 heads on a pass. On refusal it keeps the first 32 full scores and finishes the rest. The [proof](selection.md#individual-diagnostics-and-what-they-cost) bounds the probability of approving a fixed bad order with Kendall below one half. The timing exercise purchases this assurance. Head-only carries no such guarantee.

| Method over both rotations | Released head ranking | Full slots | Additional head slots | Request seconds | Faster than direct |
|---|---:|---:|---:|---:|---:|
| Direct full | 0 | 1,040 | 0 | 978.364 | — |
| Direct head | 16 | 0 | 1,040 | 366.848 | 16 |
| Stratified recall | 8 | 784 | 1,040 | 1,104.886 | 8 |
| Stratified Kendall | 0 | 1,040 | 1,040 | 1,345.074 | 0 |
| 16 pairs | 0 | 1,080 | 0 | 1,017.694 | 3 |
| Uniform 32 | 10 | 720 | 320 | 792.124 | 14 |

Physical slots include queries and padded candidate batches. The 720 uniform full slots break down into 16 queries, 512 probes and 192 fallback candidates. On released requests uniform took 427.331 seconds against 611.155. On fallback it took 364.793 against 367.209, with **no** full candidate savings. Timing variation can explain a small difference on that subset. Uniform won on six of eight subjects after aggregating the rotations. Omitting two pairs with different setup metadata still gives 12 wins in 14 and 707.169 seconds against 858.421. The headline retains all pairs. Every head ranking on these eight tasks met the Kendall target. The timed subset does not measure sensitivity to a truly bad ranking.

The direct full baseline uses the same CPU implementation, query reuse, model, inputs, batch shape and ordering. It omits folded readout and update tracing. The comparison includes input encoding, selecting the fixed draws, scores, gate checks, within-request guard polling, fallback and final sorting. No work is amortized over the two rotations. Full validation of the released decisions is outside the serving clock. In [the independent comparison](../reviews/timing/review.md), all 4,544 full and 4,312 head returns, including auxiliary returns, matched the stored references exactly.

## What else had to be paid

Across all six methods the clocks total 5,604.990 s. Nine represented setups add 35.365 s, of which 29.154 s went to model loading. Post-decision comparisons add 0.0264 s. Peak recorded memory reached 4,136,940 KiB. Startup, forced preflights, unfinished attempts, reference I/O and writing receipts sit outside those subtotals. The [guard accounting](worker.json) gives 5,730 s in logged timing job spans, with the definition and limits in [the resource report](resources.md). The offline draw has no separate timer. The remaining selection allowance after the required work was shorter than either rotation, so there was no optional third pass.

The task-bank audit is a different product. It checked multiple endpoints including both updates and cost **more** than direct scoring when fully charged. The resident uniform comparison establishes a speed benefit for the timed individual ranking requests, without a training-time, accuracy, GPU or full-audit speed claim.
