# Can certified reads save time in a warm GQA layer?

**Go.** The [initial check and endpoint](../start.md) identified a growing certified reader, a tuned shared-head split-K scan and matching BF16 captures. They use the same [decoder layer adapter](../../rekv-engineering/serving/decode.py). One small [paired driver](../../rekv-engineering/serving/paired_gqa.py) was enough. The byte ledger was left alone.

**Yes for this reader and these warm layer replays.** The median paired compact / raw time was **0.590** for a complete 64-step walk. It was **0.840** including each warm installation and graph setup. Charging the initial runs as well reversed the saving in aggregate. No inference service was stopped. These are synchronized host wall times on one shared GB10, with no power or clock controls.

## What the pair measures

Each case is one request at one layer, with 12 query heads, two KV groups, head width 128 and 64 successive visible prefixes near 32K. Four PG-19 and four RULER histories each contribute layers 0 and 27 of Qwen2.5-1.5B-Instruct. All Q/K/V words, positions and panel identities come from the [pinned seventh panel](../../rekv-engineering/panel/pins/manifest.json). Both arms append the exact same BF16 tokens and consume BF16 queries. Both return BF16. The dense control uses [tuned split-K](../../rekv-engineering/controls/README.md), including shared-head tensor-core products and FP32 reduction. Compact adds the [growing compressed representation](../../rekv-engineering/serving/README.md), immediate promotion, a certificate and exact-input repair to the raw backing. Internal computations differ by design.

The common starting point is resident inputs. Each arm builds its own state, warms on the same first row, captures a CUDA graph, restores the prefix state and runs all 64 steps. The first row never seals a tile. Each walk includes device copies into the static input buffers, appends, visibility changes, tile promotions, the actual guard and repair decisions, dense completion, assembly and a device output sink. Compact also records its guard decisions on device. The timer synchronizes at the walk boundaries. There is no forced wait after each token. These are **whole-walk times**, unsuitable for inferring isolated query p99. Both arms' final backing arrays are compared with the installed prefix and every appended pair. Host receipt copies, digests and offline checking occur outside the timing. Model loading, prefill, Q/K/V generation, downstream feedback and the serving scheduler are absent.

The [5% request](../../rekv-engineering/serving/README.md) divides head L2 error by the largest visible value L2 norm. An attention-weighted RMS request can be much tighter. This experiment addresses neither the [integer halfspace reader that closed K](../../../records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) nor the [eight-bit Qwen3 byte experiment](../../kv-cache-reuse/paid-comparisons/qwen.md). The earlier [staged Metal result](../../../records/370a7f72-f73b-49d0-b1e3-022c424a7c84.md) remains a separate negative pilot. The [prior full decoder study](../../../records/5b465d36-2bce-4a2e-adad-e3dfac0ee5ea.md) also found that context length, cohort size and setup matter. This replay holds the actual layer operands fixed across arms.

## Paired measurements

The [receipts](walks.jsonl.gz) contain one priming pair per case followed by eight alternating pairs. First arm switches with both case and repetition. Each observation divides compact by raw in the same pair. Take the median within each case, then the median over cases. The table gives that ratio and the count of cases with a ratio below one. The two orders use four pairs each per case. History and layer are repeated factors, so these are descriptive summaries.

| Included work | Both orders | Raw first | Compact first |
| --- | ---: | ---: | ---: |
| Warm walk | 0.5904 · 15/16 | 0.5896 · 15/16 | 0.6041 · 15/16 |
| Install, warm/capture, walk | 0.8404 · 13/16 | 0.9216 · 11/16 | 0.7759 · 15/16 |

The median of the per-case median walk times was 9.618 ms raw and 5.721 ms compact. Layer 0 had median ratios 0.745 and 0.984 for walk and setup-inclusive times. Layer 27 had 0.516 and 0.780. Setup is sensitive to arm order. The following sums in seconds preserve its scale. The priming column includes first-use costs observed in this process after a smoke test. It is neither a virgin installation nor a pure compilation timing.

| Arm | 128 installs | 128 warm/captures | 128 walks | Measured sum | 16 priming runs | All stages incl. priming |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw | 0.0430 | 0.3339 | 1.2383 | 1.6152 | 0.2205 | 1.8357 |
| Compact | 0.2064 | 0.4168 | 0.8104 | 1.4335 | 8.4227 | 9.8562 |

The measured saving of 0.182 s with setup did **not** amortize the extra 8.202 s in the priming pairs. Live Torch allocation increments after replay were 34,583,552–35,374,080 bytes raw and 55,446,016–57,295,360 compact. These exclude shared resident operands and do not measure peak allocation, reserved pools, or capacity under a fixed serving budget.

## Output and fallback check

Every repetition reproduced its own arm's output words and, for compact, decision words exactly. The [offline audit](audit.jsonl.gz) recomputed directed dense enclosures from the original causal prefix for all 12,288 distinct head positions **per arm**. One head per case and arm also used integer score dots, preferring a dense completion, a promotion or the final step in that order. Maximum relative error upper bounds were 0.19350% raw and 0.92494% compact. The largest accepted compact certificate was 4.999763%. All compact enclosures were within their recorded certificates. This checks the actual panel, without proving the GPU implementation for arbitrary operands.

Each compact pass over the 16 cases included 24 group promotions, 314 waves of eight reopened tiles and 89 dense head completions, all completions in layer 0. For example, PG-19 30752 at visible length 32,706, layer 0 head 0, reopened eight tiles. Its provisional bound was still 7.5229%, so it completed densely and returned a certificate of 1/128. The separate integer-dot enclosure was 0.096736% or less. This case had 27 dense completions and was the sole warm loss, at 1.1495 times raw. The pairing cannot isolate how much of that loss came from any single repair.

## Reproduction

Use the checkout root. The small audit of saved receipts needs only Python's standard library. It checks the manifest, source and output hashes, case coverage, both orders, phase sums, pressure decisions, repair IDs, seals, recorded bounds and integer spot locations.

```sh
python3 -B artifacts/kh-sprint-2026-12-19/k/check_pairs.py
```

Recomputing the bounds needs the original captured files. On Spark with adequate headroom, use isolated cache and output paths, the [pinned panel](../../rekv-engineering/panel/capture.py) as `seventh` and an empty directory as `out`. The recorded environment used Python 3.12.3, Torch 2.13.0+cu130, Triton 3.7.1, CUDA 13.0, Transformers 4.57.6 and NumPy 2.5.1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
driver=artifacts/rekv-engineering/serving/paired_gqa.py
python -B "$driver" "$seventh" --repeats 8 > "$out/walks.jsonl"
python -B "$driver" "$seventh" --audit "$out/walks.jsonl" > "$out/audit.jsonl"
python -B "$driver" "$seventh" --audit artifacts/kh-sprint-2026-12-19/k/walks.jsonl.gz > "$out/recheck.jsonl"
```

The first two commands produced the supplied receipts, compressed with `gzip -cn -6`. Their whole processes took 18.37 s and 89.64 s respectively, which include work outside the arm timers. The third command is for an independent recomputation. Ignore the audit timing field when comparing the recomputed results. The open [ReKV3a criterion](../../../records/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) still requires a full decoder under a fixed memory budget with changing cohorts, prompt and boundary latency, and useful throughput.
