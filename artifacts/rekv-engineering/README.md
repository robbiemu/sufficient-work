# Certified compact attention on natural decoder states

The reader stores an affine K10/V6 representation of each sealed 128-row tile alongside exact BF16 backing. A single initial scan uses exact signed integer Tensor Core accumulators and derives per-head error bounds. If a head fails, the reader opens a frozen set of up to eight exact tiles in parallel and checks the mixed result. Any remaining failed head uses checked dense completion. The staged current row is written exactly and updates the value scale and raw-page bounds before the read.

The target is dense real softmax attention on the same BF16 Q, K and V. The return is BF16. For each passing head the pressure bounds its Euclidean output error divided by the largest norm of any visible value row. The threshold is 5%. The packed proof assumes the prescribed rounding operations and certified seal fields. The fast checked dense branch uses scalar FP32 and returns pressure at most (5/128) on its admitted range. The broad branch uses FP64 scores where needed and returns pressure at most (1/128). An unsupported or nonfinite case poisons the affected return and sets its pressure to infinity. A caller consumes a head only if its pressure passes. [Packed arithmetic](device/packed-guard-proof.md) · [Fast dense proof](arithmetic/natural.md) · [Broad dense proof](arithmetic/proof.md) · [Row append](cache/README.md)

The [growing-cache replay](serving/README.md) measures full decoder steps,
including GPU tile promotion, and tests blocking request replacement.

## Independent near-32K validation

The frozen run used four fresh PG-19 books and four fresh RULER seeds with Qwen2.5-1.5B-Instruct. Each prompt contributes two offsets at layers 0 and 27. The 64 six-head cases cover 384 head outputs. Timing both KV groups together gives 32 complete layer cases on those same states. Every return passed an independent directed dense comparison. The largest normalized error upper bound was **0.532%** and the largest emitted pressure was **4.85%**. The fixed reader opened an exact wave in 10 groups. No independent case needed dense completion. Separate directed tests exercised both dense branches, including recovery after a query outside the compact domain. [Frozen protocol](panel/protocol.json) · [Group receipt](panel/results/heldout-groups.jsonl.gz) · [Layer receipt](panel/results/heldout-layers.jsonl.gz) · [Dense correctness tests](arithmetic/natural-check.txt)

Median synchronized-wall layer attention latency in microseconds. The first condition immediately replays the same arm. The second condition writes a 64 MiB buffer before each timed replay. The graph includes the staged row write, attention, certificate and BF16 output.

| Workload | Cache condition | Fixed compact | Packed exact | Raw split-K | Native Flash | Checked dense |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 | Same-arm reuse | **79.5** | 126.9 | 149.1 | 160.0 | 173.3 |
| RULER | Same-arm reuse | **81.0** | 126.8 | 147.1 | 157.8 | 172.8 |
| PG-19 | After scrub | **166.6** | 182.6 | 193.8 | 202.6 | 214.4 |
| RULER | After scrub | **168.0** | 181.8 | 193.2 | 201.6 | 214.3 |

The fixed reader beat each ordinary control on all 32 same-arm layer cases and beat packed exact on 31 after a scrub. The p95 paired wall ratio to packed exact was 0.723 on PG-19 and 0.679 on RULER with reuse, and 0.964 and 0.977 after the scrub. Each ratio first takes the median of the 48 matched repeat ratios for a case, then takes the p95 across cases in that workload. Cases on a prompt share a cache history. The tables describe these panels. [Layer summary](panel/results/heldout-layer-summary.json.gz) · [GPU before](panel/results/holdout-gpu-before.csv) · [GPU after](panel/results/holdout-gpu-after.csv)

The isolated group had a different crossover. Its warm median was 54.8 µs for fixed compact, 50.1 µs for packed exact and 28.5 µs for raw split-K. After the scrub the medians were 100.5, 113.4 and 122.1 µs. Compact beat packed exact in 54 of 64 groups after the scrub, and by p95 the fixed reader was 6.0% slower. Across complete layers, median attended payloads were about 16.6 MiB compact with headers and raw tail, 24.2 MiB lossless packed and 31.9 MiB raw. Cached dense and packed working-set size is consistent with the different single-group and two-group results on the 24 MiB L2 device. These sizes describe represented operands, apart from scratch and repeated transactions. [Group summary](panel/results/heldout-group-summary.json.gz) · [GB10 L2 measurement](../rekv-followup/device/page-spark.jsonl)

## Is feedback worth executing?

The refreshed-rank and frozen-rank sequential arms used the same producer, restores, certificate, arithmetic and cap. Recomputing the rank changed one of 64 paths, taking the total from 25 to 23 restored tiles. On that PG-19 state, refresh reduced warm synchronized wall time from 123 to 92 µs, and scrubbed wall time from 187 to 147 µs. The fixed parallel wave took 67 and 119 µs on the same state and opened eight tiles. We retain the fixed parallel wave as the default on this evidence. [Paired feedback receipts and timings](panel/results/heldout-group-summary.json.gz)

## Context-length replication

The same frozen reader was replayed on earlier PG-19 and RULER poses at layers 4, 13 and 27. At 8K, the complete-layer fixed median was 46.0 µs with reuse and 78.6 µs after a scrub. Packed exact took 35.0 and 62.7 µs and won all 12 cases in both conditions. Near 32K on these poses, fixed won all 12 layer comparisons to packed exact with reuse and eight after the scrub. The comparison supports using packed or raw attention for the measured short-context regime. [Depth-ladder receipts](panel/results/ladder-layers.jsonl.gz) · [Depth-ladder summaries](panel/results/ladder-layers-summary.json.gz)

At 16K the same-arm fixed median was 55.7 µs, compared with 31.6 µs for raw split-K and 51.1 µs for packed exact. After the scrub, fixed won 13 of 16 comparisons to packed exact at a median of 106.6 µs versus 113.9 µs. Near 24K, fixed won 12 of 16 packed-exact comparisons with reuse and 15 after the scrub. Its p95 ratios to packed exact were 1.369 and 1.080. One early-layer RULER group used the checked fallback for a single head. Every middle-length head passed the directed check. This crossover panel uses two earlier PG-19 books and separate RULER generations at each length. [Middle-length capture pins](panel/pins/middle-manifest.json) · [Crossover summary](panel/results/middle-layers-summary.json.gz) · [Crossover receipts](panel/results/middle-layers.jsonl.gz)

## Operating conditions

The device implementation runs fixed visible shapes with six query heads per KV group, width 128 and one decoder query per head. The two-group benchmark submits both groups concurrently and charges assembly of one 12-head output. Raw backing stays resident and uses its original capacity. The extra compact representation and headers increase persistent memory by about half. The scan remains linear in the length of the sealed prefix. Graph construction, model projection, prefill and tile promotion are outside the attention timing. [Device implementation](device/README.md) · [Lossless and raw controls](controls/README.md)

The scalar CUDA completion is bound to validated K/V and a key norm upper bound covering every visible row, including the timed append. A serving caller that changes its bound or admission status needs to renew those premises or use the broad checked path. The attention panel keeps fixed visible shapes during graph replay. The growing-cache replay varies the visible length within a fixed allocation. Paged compact storage and continuous batching remain open.

The native twelve-field sealer took 0.30 ms per tile on Spark with single-thread OpenBLAS, down from 1.83 ms in the reference. This is 2.34 µs amortized per appended row for each KV group before upload. The portable reference-BLAS build took 0.94 ms, and the Accelerate build on M3 Max took 0.24 ms. [Native host seal timing and proof](seal/README.md)

The callable `CertifiedGroup` accepts the original uint16 BF16 words, an optional library for native prefix sealing, and an optional library for fast checked dense completion. Call `read()` to synchronize and check the pressure before receiving a BF16 output. A GPU caller can use `enqueue()` and consume the head only after checking its pressure. The result uses the group's reusable output buffer. The exact-only route handles unsealed caches and compact-domain rejections within the checked dense kernel's scope. The native-sealed GPU build reproduced the timed reader's BF16 outputs bit for bit on all 64 held-out group cases. Every head passed the independent directed check again. The API test also rejected a nonfinite query and recovered on the next valid query. [Reader API](reader.py) · [Native-sealed tests](panel/verify_reader.py) · [Native-sealed holdout receipt](panel/results/heldout-native-reader.jsonl.gz)

## Reproduce

Recreate the pinned public seventh panel with [the capture wrapper](panel/capture.py) and the environment in the [previous panel recipe](../rekv-followup/opportunity/README.md). The wrapper uses the same source, tokenizer and capture checks with four further PG-19 books and RULER seeds 36 through 39. The saved manifests link each Q/K/V array to its source prompt. [Source receipt](panel/pins/source-receipt.json) · [Prepared prompts](panel/pins/prepared.json) · [Verified captures](panel/pins/manifest.json)

Use the [middle-length capture wrapper](panel/middle_contexts.py) with the sixth panel's prepared tokens to recreate the crossover panel. The middle prepared and captured manifests pin the lengths and sources. The earlier [depth ladder](../rekv-solve/validation/holdout-deeper.json) uses a separate archived schema. [Middle prepared prompts](panel/pins/middle-prepared.json)

Build the two CUDA libraries with the [device ABI recipe](device/README.md) and [checked scalar completion recipe](arithmetic/natural.md). The frozen evaluation used GB10, Torch 2.13.0+cu130, CUDA 13.0 and Triton 3.7.1. Set the input, output and library paths before running the commands from the repository root. The protocol pins the timed source files, libraries and settings. [Protocol](panel/protocol.json)

```sh
eng=artifacts/rekv-engineering
sha=dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b
rtk proxy env OPENBLAS_NUM_THREADS=1 "$cuda_python" -B "$eng/panel/benchmark.py" "$capture" \
  --manifest "$sha" --schedule parallel --budget 8 --tight --reciprocal \
  --natural-lib "$out/libnatural.so" --conditional-lib "$out/conditional.so" \
  --live --append --repeats 48 --warmup 12 --scrub-mib 64 > "$out/groups.jsonl"
rtk proxy env OPENBLAS_NUM_THREADS=1 "$cuda_python" -B "$eng/panel/layer_benchmark.py" "$capture" \
  --manifest "$sha" --schedule parallel --budget 8 --tight --reciprocal \
  --natural-lib "$out/libnatural.so" --repeats 48 --warmup 12 --scrub-mib 64 > "$out/layers.jsonl"
rtk proxy "$numpy_python" -B "$eng/panel/report.py" "$out/groups.jsonl" > "$out/group-summary.json"
rtk proxy "$numpy_python" -B "$eng/panel/report.py" "$out/layers.jsonl" --expect 32 > "$out/layer-summary.json"
```
