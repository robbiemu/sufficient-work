# Resident re-scoring with a stacked covariance guard

Each query uses a shared exact-page schedule across its six heads. The guard bounds the output error relative to the largest value-row norm. It uses a seal-time operator cap for each family of stacked value residuals. This permits a smaller certificate for the sum of unopened residuals. A live shortlist visits pages according to the mixed state after the shared prefix. The fixed controls choose the entire order from initial information and can stop after any page with the same guard. [Proof and state layout](certificate.txt)

## File-backed comparison

The third independent near-32K panel has 256 six-head groups at layers 0 and 27 of Qwen2.5-1.5B-Instruct. It uses four PG-19 books and four RULER seeds. Two Metal captures reproduced the same model operands. Sidecar widths and the gate were frozen on earlier panels. The one-page-at-a-time selector runs only in layer 0, KV group 0. The strongest tested same-layout baseline can pick from 147 initial-only orders separately by workload, layer, and group. [Freeze](frozen.json) · [Tokens](token-pin.json) · [Capture](capture-pin.json)

| Comparison with that fixed portfolio | Reader bytes saved |
| --- | ---: |
| Resident command lists on both sides | 201,088 B |
| Equal staged commands | 173,184 B |
| Fixed commands free, all reader commands charged | 3,456 B |
| 16 KiB wide spill per live decision and per extra 32 exact pages | −4,034,176 B |

With resident commands, the reader used 2,329,628,544 B versus 3,217,004,544 B for the cheapest tested packed exact scan. All 256 groups used fewer charged bytes than packed exact and passed the all-head 5% guard. P95 was 89.48% of packed exact including prefill and append. The resident margin versus the same-layout fixed portfolio was 75,648 B on PG-19 and 125,440 B on RULER. Letting fixed choose different exact suffix widths reduced the pooled lead to 3,456 B and gave fixed the lower bill on RULER. These receipts count logical accesses and modeled handoffs. [File-backed ledger](file-summary.json) · [Eager replay comparison](eager-summary.json)

The [fourth panel](fourth/README.md) retests a single batched decision against stronger fixed forecasts based on rounding uncertainty. It includes a file-backed aperture sensitivity and a matched Spark screen. The [fifth panel](fifth/README.md) tests the cheaper FP32 selector, a wider fixed portfolio, and a shared-fallback control.

## Charged reads and issuance

The replay stores the original BF16 KV pages in a separate file. Each opening reads one named 16,384-byte exact page and the two aligned 128-byte lines containing that page's coefficients. The coefficient tape writes and reads 192 bytes per unresolved page, rounded up at the end of a transfer. Each record has the six initial directed coefficient fields per head, plus the six original binary64 exponential errors. The original page and the frozen scale and rounding order reconstruct its proxy. A seal-time check verifies that reconstruction. The on-demand reader shares the guard and planning logic with the eager replay. Its integer-dot and Decimal reference runs outside issuance.

If the rebuilt and original computed proxy weights differ, their distance to the same true proxy weights costs the sum of their enclosure errors. Add this to the signed mass allowance and multiply by the value cap for the numerator. The signed arithmetic budget counts the rebuilt total mass via the original upper mass plus the rebuilt exponential error. Fixed Huber thresholds and the stored upper coefficient words reproduce the uncertainty removed on each opening. The exact suffix scores are computed once and retained until the per-head pivot is known. The 32-page aperture needs about 100 KiB of temporary suffix-score endpoints. This scratch is separate from the 7,184 B of persistent exact-stage state. Implementation-specific planner scratch, transaction waste, and occupancy require device measurements. A fresh full read and independent checked dense output handle numerical rejection. [File reads](file_pages.py) · [Reader](stacked.py)

The bank layout assumes the original raw pairs already exist in the aligned exact backing. The setup budget reads those pairs and writes the sidecars once per 64 queries. An extra full raw-layout write can be added if a deployment needs to repack the exact backing. Initial LP and forecast data are granted free to the fixed controls. Optional math reuse during the paired host replay happens after each arm has performed its named raw and coefficient reads. The reported ledger includes command staging sensitivities and 16 KiB for a two-way wide interruption. [Accounting](report_access.py)

## Reproduce

Install the pinned Qwen checkpoint with its tokenizer, the [context-ladder sources](../../../kv_decoder_context_ladder_manifest.json), and the four books under `sources/pg19/<book-id>.txt`. The [source manifest](source-pin.json) records their URLs and digests. The generation uses Tokenizers 0.22.1, NLTK 3.9.1, and Wonderwords 2.2.0. Capture uses MLX 0.32.5 and NumPy 2.5.5 on Metal. The byte replay uses NumPy 2.2.6 and SciPy 1.15.3.

```sh
src=artifacts/rekv-solve/directional/resident
sha=98e5c3a4e81a296df446f825d8449bbb63304e258b08700bd2648a806b835a8c
rtk proxy python3 -B "$src/reproduce_panel.py" prepare --checkpoint "$checkpoint" \
  --sources "$sources" --output "$out/resident-tokens"
rtk proxy python3 -B "$src/reproduce_panel.py" capture --checkpoint "$checkpoint" \
  --tokens "$out/resident-tokens" --output "$out/resident"
rtk proxy python3 -B "$src/reproduce_panel.py" verify --output "$out/resident"
rtk proxy python3 -B "$src/prices.py" "$out/resident" --manifest "$sha" > "$out/prices.jsonl"
for profile in 0/0 0/1 27/0 27/1; do
  rtk proxy python3 -B "$src/replay_dispatch.py" "$out/resident" --manifest "$sha" \
    --prices "$out/prices.jsonl" --profile "$profile" --exact-files --reuse-moments \
    > "$out/checked-${profile%/*}-${profile#*/}.jsonl"
done
rtk proxy python3 -B "$src/replay_dispatch.py" "$out/resident" --manifest "$sha" \
  --prices "$out/prices.jsonl" --profile 0/0 --exact-files --audit
rtk proxy python3 -B "$src/report_access.py" "$src"/checked-?-?.jsonl.gz "$src"/checked-??-?.jsonl.gz \
  --dense "$src/exact-dense.jsonl.gz" --alternate "$src"/checked-?-?-[0-9]*.jsonl.gz "$src"/checked-??-?-[0-9]*.jsonl.gz
```

The alternate suffix tests pass `--alt 83,16,0` or `--alt 83,64,0` for profile 0/0, `--alt 83,0,0` for 0/1, and `--alt 73,0,0` for 27/0. The pre-registration records the original eager harness. The [code pin](code-pin.json) verifies the shared guard and ordering sources for the file-backed replay. `--exact-files` takes the additional charged directory reads. `--audit` checks one fixed and one live order at two positions per prompt.
