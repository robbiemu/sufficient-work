# The unit of a query changes the Qwen comparison

[Back to the evidence guide](README.md) · [K4f](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) · [Original plan](../li-k-search/seal-boundary/plan.md) · [Independent checks](qwen-review.md)

On the continuation of a single Qwen3-0.6B dense teacher-forced history, **the eight-bit cap has the smallest lifetime bill of the five fixed methods**. The choices made on the previous 16 calls cost even less. They use the eight-bit cap on layer 0, the immediate compressed full-key scan on layer 13 and the four-bit quadratic reader on layer 27. The [plan](../li-k-search/seal-boundary/plan.md) fixes those choices for both requests. The supplied [registration](../li-k-search/seal-boundary/registration.json) and [earlier results](../li-k-search/finer-cap/heterogeneous.csv) document the order of the work. The public commit history alone gives no independent timestamp for that freeze.

## What counts as a win?

Consider a position in either burst, 16,439–16,454 or 16,567–16,582, with zero-based positions. For each of layers 0, 13 and 27, the two query heads in group zero share a cold read. The **layer p95** is the 92nd ordered cost out of 96 group calls. The **position p95** is the 31st ordered cost out of 32 sums of the three calls at the same position. Both are nearest-rank, computed separately for each method. They exclude identical query and output transfers. These are descriptive measurements made after the study. They represent neither a full decoder pass nor latency.

Every lifetime starts empty, includes the writer and all 16,583 K/V pairs per layer through the gaps, then charges every cold purchase. The [published ledger](../li-k-search/seal-boundary/lifecycle.csv) reports both totals. Here all totals include 25,471,488 B of common K/V ingress plus 147,456 B for the requested queries and actual FP32 outputs. The additive charge cancels in byte differences. The full-key reader tries seven lossless layouts per complete block and buys its selected frames and original tail. Rebuilding the entire prefix instead buys smaller layer queries at a much higher construction cost.

<!-- routes -->
| Request | Reader | Lifetime B with common traffic | Layer p95 B | Position p95 B | Positions below append |
| --- | --- | ---: | ---: | ---: | ---: |
| Mass | Eight-bit cap | 326,000,384 | 4,029,952 | 10,131,968 | 32/32 |
| Mass | Four-bit quadratic | 339,239,936 | 4,940,288 | 10,700,288 | 29/32 |
| Mass | Append full K | 371,032,960 | 3,900,288 | 10,714,240 | — |
| Mass | Rebuild full K | 1,013,293,312 | 3,805,568 | 10,278,656 | 32/32 |
| Mass | Raw full K | 470,676,992 | 5,166,336 | 14,492,416 | 0/32 |
| Mass | Earlier layer choices | 312,440,192 | 3,980,416 | 9,393,024 | 32/32 |
| RMS | Eight-bit cap | 353,874,944 | 4,172,928 | 10,502,912 | 32/32 |
| RMS | Four-bit quadratic | 379,821,568 | 5,129,984 | 11,684,608 | 22/32 |
| RMS | Append full K | 392,280,448 | 3,978,624 | 10,991,744 | — |
| RMS | Rebuild full K | 1,034,540,800 | 3,823,616 | 10,597,120 | 32/32 |
| RMS | Raw full K | 491,924,480 | 5,246,464 | 14,800,384 | 0/32 |
| RMS | Earlier layer choices | 351,188,352 | 4,041,216 | 10,245,248 | 32/32 |
<!-- /routes -->

The earlier choices beat the immediate append scan on all 32 position sums for both requests. Their pooled layer p95 is **80,128 B higher** for mass and **62,592 B higher** for RMS. A pooled layer statistic mixes three distributions and ignores which expensive calls occur together. The selective method on layer 27 can compensate for a more expensive layer 0 on the same position. A useful next test would fix the aggregation unit in advance, repeat the earlier choices on independently selected texts and include the rest of the layers.

The eight-bit cap saves 45,032,576 B and 38,405,504 B against immediate append. This makes it the useful fixed baseline. The four-bit quadratic method still earns its place. Relative to eight-bit caps everywhere, the earlier choice of quadratic on layer 27 saves 22,407,552 B and 11,340,672 B, more than the respective losses of 8,847,360 B and 8,654,080 B on layer 13. [Per-layer accounting](../li-k-search/review/seal-boundary/review.md)

## Which guarantee did the reader buy?

**Mass** requires at most 1/40 of the original softmax mass outside the retained rows. **RMS** bounds Euclidean error in the actual FP32 vector by 5% of the original attention-weighted value RMS. Each request has its own decisions. A postdecision observer can check both metrics against all original words.

| Eight-bit cap on head 1 | Request | Mass outside retained rows | Actual error / weighted RMS |
| --- | --- | ---: | ---: |
| Layer 27, position 16,580 | Mass | 2.202574–2.202575% | **5.824447–5.824448%** |
| Layer 13, position 16,569 | RMS | **2.729623–2.729624%** | 0.732838–0.732839% |

The first call passes its mass test and exceeds the RMS target. The second passes RMS while exceeding the mass target. See the [opposite requests on the very same inputs](qwen-review.md#the-two-stopping-requests-can-disagree-in-either-direction) and the [integer enclosures](qwen-audit/cross.json). A visited key can still fall outside the retained set. This distinction matters for [K3](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md), which asks for a certificate on unopened regions and key-side p95 on its own pinned traces.

[Recompute the table](qwen-audit/routes.py) from the per-call resource receipts and per-layer construction charges. [Reproduce the decisions](REPRODUCE.md) from the archived BF16 words. All 960 cold requests issued. The next model state came from the dense computation. Scratch bandwidth, model feedback and serving time require separate measurements.
