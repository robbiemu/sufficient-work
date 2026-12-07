# Independent review of the regional and value budgets

The audit rebuilt the charged layer totals and nearest ranks from the per-group receipts and the matched static archive. It verified every original NPZ and the native BF16 Q, K and V words for 12 source and 12 separate transfer histories. It checked the publication, appends, output gates, ordinary mass ratios and closed-record counts. The two transfer alternatives were frozen after their same-query source diagnostic and before either alternative ran on transfer. The original 0.010 transfer was available when those settings were frozen. The local scratch timestamps agree with the freeze order. [Independent totals, digests and freeze checks](receipt.json)

The 0.015 regional proposal lowers packed key-side p95 on both cohorts. With the value-selection reserve removed, the source and transfer save 752,059,776 B and 147,536,896 B. Only selected V and residual-spool reads improve relative to the reserved selection at the same key budget. All 3,036 source and 751 transfer warm receipts preserve key closures and ordinary endpoints. The changed allowance is downstream of the nominal masses used for routing. This keeps the prior order recurrence, although the receipt lists the exact closure mask and ordinary endpoints without serializing the rank array. All issued bounds pass their two gates. The largest output certificate on transfer is 4.998117%, with a largest observed error of 0.428830% on that call.

Native reruns independently reconstructed the archived static comparator and verified the regional output, bounds, value mask and byte decisions on 314 warm calls. That includes 189 calls with the reserved 0.015 policy, 63 with 0.020 and 62 with the zero-reserve 0.015 policy. The original streaming reference was checked where the value selection uses the original reserve. At PG-19 30312, offset 61, the reserved 0.015 proposal improves the joint delta from −260,864 B to −293,504 B by closing 32 exact tiles instead of 29. At PG-19 26493, offset 41, the larger proposals increase K closures and raise the combined traffic. The aggressive policy preserves the positive paired tails on both transfer 16K cells and PG-19 24K.

## Reproduce

Use Python 3.12.10, NumPy 2.5.5 and `RECEIPTS` prepared by the [main unpacking command](../../README.md#replay). Set the two native capture roots as in the parent instructions. For the original producer scratch tree only, `--check-original-timestamps` additionally verifies mtimes. The archived audit verifies the content fingerprints independently of its extraction time.

```sh
audit="$REGION_PACKET/budget-screen/independent-review"
rtk proxy cp -R "$REGION_PACKET/stream-extension" "$RECEIPTS/"
rtk proxy cp -R "$REGION_PACKET/budget-screen/no-value-margin" "$RECEIPTS/budget-screen/"
rtk proxy cp "$REGION_PACKET/budget-screen/freeze.json" "$REGION_PACKET/budget-screen/margin-freeze.json" "$RECEIPTS/budget-screen/"
rtk proxy cp "$REGION_PACKET/stream-extension/region_screen.py" "$REGION_PACKET/stream-extension/reference_regions.py" "$RECEIPTS/budget-screen/no-value-margin/"
for source in "$audit/"native-*
do
  name=${source##*/}
  rtk proxy mkdir -p "$RECEIPTS/independent-budget-native/$name"
  for file in "$source/"*.json.gz
  do
    base=${file##*/}
    rtk proxy gzip -cd "$file" > "$RECEIPTS/independent-budget-native/$name/${base%.gz}"
  done
done
rtk proxy "$REPLAY_PYTHON" -B "$audit/audit_budget_transfer.py" "$RECEIPTS" "$REPO" "$TRANSFER_BF16" \
  --source-bf16 "$GROWING_BF16" --native "$RECEIPTS/independent-budget-native" > "$RECEIPTS/budget-audit.json"
```

The [replayed native receipts](native-.015/) give the case IDs, offsets, inputs and policy in each run. To regenerate them use the matching parent replay with `--case` and the saved `run.json` offsets. Omit `--trust-archive` to reproduce native static decisions, and use `--verify-reference` on the three reserved native runs. Regenerated reports agree except for the note about original scratch timestamps.
