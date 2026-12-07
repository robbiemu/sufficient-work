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

The rolling allowance earns most of the advantage on these inputs. The centered row bound skips slightly more refinement bytes than plain rolling and spends more on metadata. Spectral rolling saves 46,901,376 B more than plain rolling after those costs, with a paired sampled-stack p95 change of −16,662,656 B against the complete reader. All head bounds passed and those development runs needed no fallback. The report records paired percentiles, gate slack, and omitted refinements by arm. The seal-time arithmetic required to build a spectral radius is a separate cost from serialized traffic.

A scalar example explains why the allowance matters. An exact suffix contributes zero error with mass and weighted energy both one. A tile contributes another unit of each and a coarse numerator-error bound of .07. It exceeds the isolated .049 allowance and fits the combined .098 allowance. If complete values use four bits throughout a tile, the nested code has no refinement left to omit and the metadata still costs bytes.

## Policy freeze

Only the least costly certified arm on the two development histories entered the holdout. The frozen manifest names the source digest, the all-head acceptance rule, its retry contract, the candidate selection rule, the 18 held-out input identities and every sampled offset. The policy is the compact spectral summary with rolling allowance at all layers and group sizes. The holdout counts only the selected query calls. It includes the writer and total appends at every visited context. [Frozen plan](freeze.json) · [Input preparation manifest](inputs.json)
