# Certificate ablation and frozen three-model replay

The first review of PR #16 asked which parts of the growing-cache certificate repay their traffic. The development test crosses three error summaries with two allowances. The holdout uses the selected policy with one decision for all query heads sharing each value tile. [Review](https://github.com/robbiemu/sufficient-work/pull/16#issuecomment-7495558551) · [Original one-tile method](../cross-layer-rolling/method.md)

## Development ablation

Both ranges of allowance use the same exact BF16 keys, 128-row tiles, reverse scan after the exact local suffix, nested values, all-head gate, and final 5% bound. The tile-local gate compares a proposed coarse tile to its own 4.9% numerator allowance. The rolling gate compares accumulated error with the allowance on all rows processed to that point. The complete reader chooses its cheapest tested aligned encoding for each tile. The row codes and original-value target are shared.

The plain summary stores an upper bound on each coarse row's residual norm. The centroid row summary adds a BF16 center and stores a radius for each centered row. The spectral summary uses the same center, a bound on its error and a bound on the operator norm of the centered error matrix. Each format pays for the records it needs. The shared energy and full-code residual fields use directed binary16 endpoints. The physical certificate strides are 768, 1,024 and 784 bytes, respectively. The compact spectral format pays for the old boundary line at a seal and reuses the shared line between neighboring records on a scan.

Two existing Qwen2.5-1.5B-Instruct development histories at nominal 32K contribute 728 group calls and 4,368 head certificates per arm. The comparator bills 9,313,892,480 B on sampled queries, all appends, the cold writer and reached seals. A negative delta favors the candidate. [Development summary](development-summary.json) · [Development ledgers](development/)

| Error summary | Allowance | Charged delta | Refinement bytes omitted |
| --- | --- | ---: | ---: |
| Plain row | Tile-local | +169,094,528 B | 0 |
| Plain row | Rolling | −294,596,352 B | 463,690,880 |
| Centered row | Tile-local | +223,227,264 B | 0 |
| Centered row | Rolling | −243,575,168 B | 466,802,432 |
| Centered spectral | Tile-local | +172,549,504 B | 0 |
| Centered spectral | Rolling | −341,497,728 B | 514,047,232 |

The rolling allowance earns most of the advantage on these inputs. The centered row bound skips slightly more refinement bytes than plain rolling and spends more on metadata. Spectral rolling saves 46,901,376 B more than plain rolling after those costs, with a paired sampled-stack p95 change of −16,662,656 B against the complete reader. All head bounds passed and those development runs needed no fallback. The report records paired percentiles, gate slack, and omitted refinements by arm. The seal-time arithmetic required to compute the spectral-norm bound is a separate cost from serialized traffic. The writer uses the new directory extent to price reading the old directory at a seal. This convention charges the candidate one additional 128-byte directory line at the second seal on the frozen holdouts.

A scalar example explains why the allowance matters. An exact suffix contributes zero error with mass and weighted energy both one. A tile contributes another unit of each and a coarse numerator-error bound of .07. It exceeds the isolated .049 allowance and fits the combined .098 allowance. If complete values use four bits throughout a tile, the nested code has no refinement left to omit and the metadata still costs bytes.

The first sealed tile on development PG-19 book 30312, layer 0, group 0 at offset 16 gives a native example. The worst rolling numerator bound in weighted-RMS units is .04842 with the spectral fields, .09463 with plain row fields and .09262 with centered row fields. Only spectral rolling fits the .049 gate across the six heads and skips the 6,400-byte refinement. The spectral tile-local gate also fails. [Worked native trace and fallback fixtures](checks.json)

## Policy freeze

Only the least costly certified arm on the two development histories entered the holdout. The frozen manifest names the source digest, the all-head acceptance rule, its retry contract, the candidate selection rule, the 18 held-out input identities and every sampled offset. The policy is the compact spectral summary with rolling allowance at all layers and group sizes. The holdout counts only the selected query calls. It includes the writer and total appends at every visited context. [Frozen plan](freeze.json) · [Input preparation manifest](inputs.json)

## Frozen holdout

The panel contains 18 model–history runs on six source prompts, with PG-19 and RULER-derived text at 16K, 32K and 64K. Each run generates 384 consecutive queries across a one-time cold write and three new 128-row decode seals. The reader evaluates the same 22 frozen offsets per history at every layer, comprising cold construction, every reached seal and 18 warm queries. All 384 positions contribute their applicable append writes. The final visible length is nominal minus 64 rows. The RULER-derived prompts contain the essay and four needles. The trailing retrieval question lies beyond the prefix, so the panel evaluates continuation traffic. [Model and input scope](capture/README.md) · [Pinned capture manifests](capture-manifests/)

The frozen reader certified all **179,520 sampled head outputs** at 5% weighted value RMS or less. It saved **38,235,971,328 B (5.78%)** against the minimum-cost complete code per tile over these sampled calls plus all writer charges. The reduction held at **396/396** summed-stack positions. The largest directed bound was 4.900019% and the largest dense-audited error was 4.410013%. The actual replay covers 552 model–history–layer combinations. The same 18 runs supply these correlated observations. [Complete layer bills and masks](holdout/) · [Per-history cold, seal and warm results](holdout-cells.json) · [Billing verification](verified-panel.json)

| Model | Heads per KV group | Nominal size | PG-19 saving | RULER-derived saving | Lower paired p95 in both |
| --- | ---: | ---: | ---: | ---: | ---: |
| Qwen2.5-1.5B-Instruct | 6 | 16K | 5.38% | 5.14% | 27/28 |
| Qwen2.5-1.5B-Instruct | 6 | 32K | 5.17% | 5.00% | 27/28 |
| Qwen2.5-1.5B-Instruct | 6 | 64K | 4.89% | 4.62% | 28/28 |
| Qwen3-0.6B | 2 | 16K | 6.17% | 6.15% | 28/28 |
| Qwen3-0.6B | 2 | 32K | 6.35% | 5.95% | 28/28 |
| Qwen3-0.6B | 2 | 64K | 5.96% | 6.00% | 28/28 |
| SmolLM3-3B | 4 | 16K | 5.67% | 5.54% | 35/36 |
| SmolLM3-3B | 4 | 32K | 5.56% | 6.19% | 35/36 |
| SmolLM3-3B | 4 | 64K | 5.31% | 5.89% | 35/36 |

The last column intersects the layers with negative same-position paired p95 byte changes in each workload. It totals 271 of 276 model–context–layer cells. The percentages sum each history's sampled query transfers and all writer charges, including unsampled warm appends. At 64K, the two Qwen models use unchanged rotary frequencies past their configured positions. SmolLM3 stays within its configured 65,536 positions. The three models differ in depth, score normalization and RoPE placement as well as sharing size. This tests transfer across architectures.

Every trajectory finished before an official generation stop. The pre-stop slice therefore matches the fixed-length results. The selected reader needed no retry on the sampled panel. [Independent numerical and wire review](audit/README.md) · [Replay commands](reproduction.md)

The holdout still scores all exact keys. The companion assessment uses the new operands to screen sublinear candidate generation and prices the margin for a bounded-workspace serving experiment. [Index and serving assessment](assessment.md)
