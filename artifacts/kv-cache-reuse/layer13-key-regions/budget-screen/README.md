# Regional and value-selection budgets

The streaming reader partitions a 5% weighted-RMS output certificate across closed-tile contributions and selected coded values. The ordinary missed-mass check stays at 2.5%. This follow-up varies the region proposal allowance and then the reserve kept by the value-selection heuristic. The final directed output check stays at 5% in every arm. [Original streaming reader and billing](../README.md#streaming-scratch-and-enforced-mass-gate)

## Proposal allowance

The source diagnostic tried 0.005, 0.010, 0.015 and 0.020 over the same 61 warm calls from twelve histories. These are sparse-offset queries. Ranking uses the previous sampled call. The 0.015 allowance won 58 calls and saved 12,168,064 warm bytes, compared with 58 and 12,011,904 B under 0.010. The 0.020 allowance saved 12,176,384 B and had one fewer win. The other source results were available when the two higher proposals were frozen for consecutive transfer. The earlier 0.010 transfer result was already known. [Proposal freeze](freeze.json)

| Regional allowance | Transfer wins | Transfer lifetime saving | Joint key p95 of raw BF16 K | Pooled joint paired p95 change |
| --- | ---: | ---: | ---: | ---: |
| 0.010 | 693/768 | 135,623,680 B | 71.34193% | +0.24603 pp |
| 0.015 | 695/768 | 136,406,016 B | 70.95322% | +0.25499 pp |
| 0.020 | 684/768 | 134,668,672 B | 70.68481% | +0.33522 pp |

The matched packed key comparator uses 71.13684% of raw BF16 key bytes at p95. Both larger proposals reduce that key-side p95 and reduce paired joint p95 in PG-19 32K and RULER 24K and 32K. PG-19 book 26493 at offset 41 closes 9, 12 and 13 of the nominated tiles as the allowance grows. Joint losses rise from 159,360 B to 184,960 B and 219,904 B on that call. The paid values and scratch influence where another closed key tile pays. [0.015 transfer](transfer-.015-summary.json) · [0.020 transfer](transfer-.02-summary.json)

## Value selection with zero reserve

The original heuristic keeps a 0.001 reserve in the coded-domain selection allowance. Removing the reserve at the 0.015 regional proposal saved 952,704 B on the 61 source warm calls before it was frozen for consecutive transfer. An attempt with a bound above 5% still takes the charged static retry. The comparison uses the same immutable key and value formats, inputs, two-group billing and phase costs. It keeps the ordinary-mass gate. Ranking derives from the same nominal masses before value selection. [Reserve freeze](margin-freeze.json) · [Changed selection source](no-value-margin/paid_regions.py)

| Workload and context | Main static p95 | Main paired change | Transfer static p95 | Transfer paired change | Transfer warm paired change |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 16K | 50.39% | +0.20993 pp | 51.11% | +0.31697 pp | +0.22850 pp |
| PG-19 24K | 48.52% | −0.84105 pp | 50.17% | +0.24634 pp | +0.19903 pp |
| PG-19 32K | 46.27% | −0.87721 pp | 47.92% | −0.17684 pp | −0.28308 pp |
| RULER 16K | 46.94% | +0.05037 pp | 52.21% | +0.48986 pp | +0.34750 pp |
| RULER 24K | 48.50% | −0.64758 pp | 49.88% | −0.22513 pp | −0.52153 pp |
| RULER 32K | 44.94% | −0.41515 pp | 51.27% | −0.22786 pp | −0.39021 pp |

P95 traffic is expressed relative to the full raw BF16 K+V bill on the same invocation. A paired change ranks the normalized candidate and static differences. The main panel saved 752,059,776 B with 2,967 wins across 3,072 invocations. The separate transfer saved 147,536,896 B with 711 wins across 768 invocations. All 24 individual lifetimes beat packed static. The two-group key-side p95s were 70.69680% and 70.95322% of raw BF16, against 71.17414% and 71.13684% for the packed scan. The maximum ordinary unopened mass bounds were 0.817081% and 0.883414%, and the largest issued output bound was 4.998117%. Every emitted head certified, with zero fallbacks and zero mass-triggered extra opens. Routed warm transfer calls closed 7–32 whole 128-row key tiles. [Main summary and marginal p95s](margin-full-.015-summary.json) · [Transfer summary and marginal p95s](margin-transfer-.015-summary.json) · [Independent review](independent-review/README.md)

On transfer, eliminating the reserve changed 540 warm masks. It saved 9,328,768 B of selected-value reads and 1,802,112 B of residual spool reads while preserving the opened exact key sets and ordinary endpoints. The last three losing warm cells are positive even after paying only the reduced value selection. Waiving just the excess relative to the comparator's selected-value bill would reduce their warm paired p95s to −0.33546 pp on PG-19 16K, −0.55571 pp on PG-19 24K and −0.40285 pp on RULER 16K. Waiving other excess transfers while charging synopsis and selected V still leaves the RULER 16K warm tail positive. The same-mask grants are priced counterfactuals. An implementable improvement would need a tighter paid key–value association that preserves the 5% check on these calls. [Counterfactual replay and pinned inputs](tail-headroom.json) · [Repricing source](tail_headroom.py)

## Replay

Use the [parent packet's replay instructions](../README.md#replay) and paths to both native inputs and matched comparators. Run the original streaming program with the indicated `--regional-budget` for each run. The four `epsilon-*` source diagnostics use `--offsets 0 1 7 31 63`; the other source and transfer tests use `--all-offsets`. Both modes also add the positions on each side of a reached seal. Use `--trust-archive` to price the pinned comparator calls. The independent replay uses native operands and recomputes the comparator.

```sh
variant="$NEW_OUT/no-value-margin"
rtk proxy mkdir -p "$variant"
rtk proxy cp "$REGION_PACKET/stream-extension/region_screen.py" "$REGION_PACKET/stream-extension/reference_regions.py" "$variant/"
rtk proxy cp "$REGION_PACKET/budget-screen/no-value-margin/paid_regions.py" "$variant/"
rtk proxy "$REPLAY_PYTHON" -B "$variant/region_screen.py" "$REPO" "$TRANSFER_BF16" "$NEW_OUT/margin-transfer" \
  --jobs 4 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .015 --mass-limit .025 \
  --all-offsets --trust-archive --manifest "$REPO/artifacts/kv-cache-reuse/layer13-holdout/manifest.json" \
  --baseline-dir "$RECEIPTS/transfer-static"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/budget-screen/tail_headroom.py" \
  "$RECEIPTS/budget-screen/margin-transfer-.015" "$NEW_OUT/tail-headroom.json"
rtk proxy cmp "$NEW_OUT/tail-headroom.json" "$REGION_PACKET/budget-screen/tail-headroom.json"
```
