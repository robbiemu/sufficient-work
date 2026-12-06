# Bounded FP32 re-scoring on the fifth holdout

The FP32 selector keeps the verified stacked certificate, the initial bitmap and the 128-byte shortlist. It greedily covers the observed deficits, improves the cover with two swap passes and checks one smaller cover. The selected subset changes only the order of named exact reads. The signed guard authorizes every return. The faster proposal and exact suffix widths were frozen before replaying the new prompts. [Freeze](../swap-freeze.json) · [Proposal](../swap_replay.py)

## Matched re-scoring comparison

The active profile is layer 0, KV group 0. The fixed portfolio includes 147 original forecasts, the virtual batch and 36 rounding-prior dynamic programs. It also gets 32- and 64-page apertures in addition to the frozen 16-page aperture. The cheaper fixed control in both workloads used 16 pages. Both arms can stop after any exact page.

| Active-profile savings versus the best tested fixed plan | PG-19 | RULER | Total |
| --- | ---: | ---: | ---: |
| Both arms pay their command staging | 26,624 B | 44,800 B | 71,424 B |
| All fixed commands free | 11,776 B | 30,464 B | 42,240 B |
| All fixed commands free and 256 extra bytes per live decision | 5,120 B | 25,344 B | 30,464 B |

All 64 active groups passed. The live selector actually ran on 46. The paired result is the same when both readers run identical fixed fallbacks in the other three profiles, with their charges included. The signed-state spill test reverses the result. [Matched fallback comparison](shared-fallback.json)

## Full frozen reader

All 256 groups passed the directed 5% cap with zero dense completions. The full reader used 2,357,093,632 B at equal staging versus 3,224,487,936 B for the cheapest tested packed exact scan. Every group beat that exact scan. P95 was 90.22% including prefill and append. Adding a full exact-layout write, two transfers of all suffix score endpoints, and a 256 KiB Gram-workspace round trip at prefill raises p95 to 93.16%, with 255 groups still below dense. The strongest matched fixed portfolio used 79,616 fewer bytes overall. Allowing alternate apertures for fixed increased its pooled lead to 389,888 B. The differences outside the active profile come from the frozen choice of fixed fallback schedules. [Full ledger](summary.json)

The corrected native selectors test one smaller cover, like the frozen Python policy. On the 46 live decisions, both CPU variants matched their Python orders. A new file-backed replay with the shorter native order reproduced every issued page, guard and charge on the 64 active groups. The corrected shorter CUDA proposal took 10.49 µs at p95 in the synthetic mixed batch of 32, versus 12.17 µs for the full proposal and about 1 µs for a fixed copy. End-to-end serving remains open. [Corrected selector and Spark runs](../../../spark/live-selection/batch/optimized/README.md) · [Native decoder replay](../../../spark/live-selection/batch/optimized/single-shrink/fifth-native-replay.json)

## Reproduce

The fifth panel uses PG-19 books 15562, 22424, 25773 and 26183 and RULER seeds 28–31. All inputs follow the same 64-token capture and eight-offset schedule as the prior panel. The public-source recipe reproduced the token inputs. Two Metal captures produced matching BF16 archive hashes. Replaying the active profile from the second capture reproduced the full order and byte ledger. [Source pins](sources/receipt.json) · [Token pin](pins/prepared.json) · [Capture pin](pins/manifest.json)

Follow the [environment and capture instructions for the fourth panel](../fourth/README.md), with this directory as `$panel`. Use all scanned PG-19 files in the source receipt when reproducing the selection rule. The new prepared manifest digest is `347046520012e7529b5b4e702e7fb4a9dae7e3157745f49ab06c1fa60c51d89a`. The new capture manifest is `9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6`.

```sh
src=artifacts/rekv-solve/directional/resident
panel="$src/fifth"
sha=9a19b473459e51d2e44a5476bf21ff7375a3c276f83d9f378b0c29a008c811c6
rtk proxy python3 -B "$src/prices.py" "$out/fifth" --manifest "$sha" > "$out/prices.jsonl"
rtk proxy cc -O3 -dynamiclib -ffp-contract=off "$src/risk.c" -o "$out/risk.dylib"
rtk proxy env REKV_RISK_LIB="$out/risk.dylib" python3 -B "$src/swap_replay.py" \
  "$out/fifth" --manifest "$sha" --prices "$out/prices.jsonl" --profile 0/0 \
  --freeze swap-freeze.json --batch-orders --exact-files --reuse-moments
rtk proxy python3 -B "$src/report_access.py" "$panel"/checked-?-?.jsonl.gz "$panel"/checked-??-?.jsonl.gz \
  --freeze swap-freeze.json --dense "$panel/exact-dense.jsonl.gz" \
  --alternate "$panel"/checked-?-?-[0-9]*.jsonl.gz "$panel"/checked-??-?-[0-9]*.jsonl.gz
rtk proxy python3 -B "$panel/shared_fallback.py" "$panel/summary.json"
```

Pass `--audit` without `--reuse-moments` for the independent directed dense reference. For alternate apertures pass `--alt 83,32,0` or `--alt 83,64,0` in 0/0, `--alt 83,4,0` in 0/1, and `--alt 73,0,0` in either layer-27 profile. The passive profiles use the same invocation without `--batch-orders`.

For the shorter-tail check, substitute `$panel/two_tail_replay.py` for `$src/swap_replay.py` and add `--methods A_batch8`. Compare named exact pages, coefficient reads and issued guard endpoints with the full-tail arm. [Shorter-tail replay](two_tail_replay.py)
