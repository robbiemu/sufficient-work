# Independent layer-13 review

The reviewer began fresh from the published K criterion and frozen panel. The original decode-seal prototype retained a live view of a resizable key stream. The corrected replay explicitly releases the read views before it appends to the stream. The separate reproduction then completed both KV groups through the decode seal on the archived 24K RULER seed 40. [Replay source](../replay.py)

On fresh 24K RULER seed 74, the reviewer checked both groups at offsets 0, 17, 18, 145, 146 and 255, including both append seals. The audit rebuilt the physical line union of selected values, round-tripped signed residual records, checked the norm of each omitted residual column with 58-digit decimal arithmetic, and regenerated the previous paid-mask feature. It checked the zero extension to new tiles and the replacement snapshot against the certified mean radius. Matched masks, bills and emitted vectors agreed. The exact integer logits and 60-digit moments at offset 17 gave the group-0 head-0 errors 0.0278%, 0.4363%, and 0.3359% for static, shared and complete respectively, all within their returned bounds. The selected receipt reproduced byte for byte in a second run. [Selected events](frozen-sample.json) · [Independent evaluator](independent.py)

The aggregation rechecked all 3,072 layer invocations against the plan and receipt identities, summed both groups before ranking, and computed nearest-rank p95s from exact rational fractions and paired differences. All six context cells and both workload pools passed for both selective arms. The review checked the summed lifetime totals and all per-head error receipts. These checks support K's output certificate and charged reads on this captured append-only regime. Scratch and storage refer to the serialized line model. [Independent aggregate](aggregate.json) · [Aggregation audit](panel.py)

The numerical boundary places a common first-coordinate product of `2^120` in two BF16 scores and adds a smaller second-coordinate product to one score. Ordinary binary64 scoring loses their difference. The exact-integer shifted scores recover it, and the complete coded result passes its directed error bound. This is a boundary of the binary64 dense audit when carried outside the frozen panel. [Boundary fixture](boundary.py) · [Boundary receipt](boundary.json)

```sh
packet=artifacts/kv-cache-reuse/growing-layer13
python_bin=/absolute/python
work=/absolute/scratch

rtk proxy "$python_bin" -B "$packet/review/independent.py" "$packet" "$BF16" \
  "$packet/manifest.json" ruler-niah_multikey_1-seed-74-24576 "$work/selected.json" \
  --offsets 0 17 18 145 146 255 --decimal-offset 17
rtk proxy cmp "$work/selected.json" "$packet/review/frozen-sample.json"
rtk proxy "$python_bin" -B "$packet/review/panel.py" "$packet" "$work/aggregate.json" \
  --sample "$work/selected.json" --source-summary "$packet/summary.json"
rtk proxy cmp "$work/aggregate.json" "$packet/review/aggregate.json"
rtk proxy "$python_bin" -B "$packet/review/boundary.py" "$packet"
```
