# T and C research on Spark

The T/C run starts from the six existing questions and records a matched exact reference for each. The first trace uses a pinned Qwen2.5-0.5B checkpoint, eight short English prose documents and eight short Python documents. Four separate prose documents define validation directions and four set thresholds. Each evaluated document contributes 31 next-token positions. The same capture supplies both quantization projections. [Trace manifest](../artifacts/tc_spark_trace_manifest.json)

| Node | Initial finding |
| --- | --- |
| [T1](../records/33625070-a31e-4777-819b-a5406f8229ea.md) | Exact validation factors beat the truncated screen when batching is free. Fixed small-batch warm wins on the code cohort occurred at cutoffs that rejected all rows. |
| [T2](../records/6cbee77e-2242-4aa0-b583-a151264b00d9.md) | One tuned query ran in 3.56 ms including setup versus 8.54 ms for dense on the first prose cohort. Four queries mostly paid for a full shared fallback. |
| [T3](../records/85bc38e0-14ce-42b4-8f08-4e112c777a3f.md) | The width-768 control reduced Spark CPU whole-pool time from 133.91 to 90.94 ms. The full batched reverse won all 42 CUDA comparisons. |
| [C1](../records/bed373e5-afba-402a-898e-b4bc2afa8518.md) | FD plus exact fallback won for a wide synthetic rank-four bank on two CPUs. Direct scoring or exact Gram methods won on the Qwen CUDA traces. |
| [C2](../records/3014e4aa-1f96-4db2-bd6f-04262626df79.md) | Both trace cohorts certified 17 of 14,336 prefix codes and paid for a shared 895-column fallback. |
| [C3](../records/eb2e6e9d-0397-4bc0-868c-8e3b8b273f6d.md) | Boundary moments used less state. The dense counted histogram was fastest on 20 of 24 trace cases and scored every deferred candidate exactly. |

The exact rational T2 oracle passes its 8,000 cases. One shifted Spark pair differs between FP32 and FP64 at a score near zero. T3 also records a postselected ReLU-boundary example where changing the forward precision changes the target. These cases distinguish the exact-arithmetic bounds from the working-precision replay.

## Reproduce the initial replay

Use the pinned checkpoint revision and SHA-256 values in the trace manifest. The original training-data comparison uses the pinned scikit-learn 1.7.2 digits asset recorded under T3. The first capture and its recorded commands use Python 3.12.3, PyTorch 2.11.0+cu130, NumPy 2.3.5, Transformers 5.12.1, and safetensors 0.8.0 in the arm64 image `lmsysorg/sglang:v0.5.17-cu130-runtime` with image ID `sha256:60cd35a0f8d4c88d5f3e090ae7a6a0d9a4792747222fb980219b22faf394b489`. GPU timings use an NVIDIA GB10. Timed runs were serialized and checked against a dense or exact reference as described in the records.

```sh
python scripts/capture_tc_traces.py --checkpoint CHECKPOINT --output-dir INPUT
```

Run the commands in the result records with the generated paths. The original inputs and model weights can be regenerated from their manifests. The committed artifacts contain the digests, split provenance, comparisons, and run parameters.

[Research map](../investigation/README.md)

## Public replay and cross-pollination

The follow-up kept the pinned checkpoint and added 96 disjoint test parents per workload from WikiText-2 and CPython. Two separate sets of 12 prose parents supplied validation directions and tuning cutoffs. At 1,152 positions per workload, the tuned single-query T2 screen used 39.29 versus 41.36 ms on WikiText and 38.91 versus 41.95 ms on CPython. All 9,216 four-query candidate comparisons across the two workloads agreed with FP64, and shared dense scoring stayed faster. The rank-16 C2 screen still took the 895-column exact suffix, and the C3 histogram was fastest on all 12 wide public scale banks. [Public follow-up](../records/a0076ccb-1cf6-4da0-9b7c-f4fb8a9e5670.md) · [Public trace manifest](../artifacts/tc_spark_public_trace_manifest.json)

| Transfer | Outcome |
| --- | --- |
| T1 → T2 | A projection saved 17 additional fallbacks at 128 pivots and a cutoff selecting 58/248. A 256-pivot rank-free screen read fewer class rows and ran faster after setup. [T1a evidence](../records/5665d8ff-c9ff-4431-82d6-759095437f93.md) |
| C1 → C2 | Two retained sketch levels reached only 18/14,336 prefix codes on every pinned cohort. An exact family has identical retained fine and coarse summaries and different second rounding codes. [C2a evidence](../records/cd4f9a4e-82f4-42ea-9785-054ea99ac6bc.md) |
| T1 ↔ C1 | Fine T1 factors reduced residual dot work while exact validation factors ran faster. Sample-side C1 projection doubled the fitted rank under a fixed state cap and showed a CPU win on the rank-twelve control. Dense GPU scoring remained faster on the Qwen traces. [C1a evidence](../records/54167b04-5f08-49f8-8965-3f14c8565cee.md) |
| K → T2 | A weighted class centroid certifies an exact example that the ordinary bounds leave unresolved. On the four-query traces it adds about 17 MB of query-plan state and leaves fallback counts unchanged. [T2a evidence](../records/df21a5dc-088e-42b1-b053-c3e3e8c82dc6.md) |
| C3 → H | Fixed-grid moments give exact loss on transformed values. An exact Walsh example with identical original magnitudes gives opposite preferred mask parity. [Walsh evidence](../records/46b958ec-9321-43b8-a496-d1bced5fe68f.md) |
| C3 → deferred winner | Coarse eight-code cells certify 34/36 banks and grids before refinement. Every measured winner agrees with exact counts. The timed dense histogram usually wins on elapsed time. Wider cells trade smaller accumulator and refinement tensors for extra reads. [C3a evidence](../records/11860bb4-bcce-4e98-aa5b-4ff295ec0dc8.md) |

A separate directed-rounding T2 audit pins the previously observed FP32 mismatch to an exact positive score between $4.66355\times10^{-12}$ and $4.72716\times10^{-12}$. The real-arithmetic interval is independent of the GPU FP32 and FP64 comparisons. [Cutoff audit](../records/5a15a336-0425-4313-aca3-3dc269303cd3.md)

The records include exact witness commands, the matched timing ledgers and the bounds' assumptions. The map keeps the questions open for further checked evidence.

The separate T follow-up develops class-row lower bounds, mean-gradient and checkpoint certificates, and matched CPU and CUDA comparisons. [T follow-up](t-follow-up.md)

## Tiled W4A8 service on three checkpoints

The [cost follow-up under C](../artifacts/pr22-cost/README.md) uses a separate fixed problem. The same weight must serve two batches. The caller gives an error ceiling on the second batch and asks for the mask minimizing error on the first. It can also ask for that optimum's exact value. A mask-only timing cannot answer the second request.

The [floating reference](../artifacts/pr22-cost/thresholds/README.md) preserved the order of all winning masks in 824 instances but shifted every budget where the winner changed. The [interval test](../artifacts/pr22-cost/rectangle/README.md) determines exactly which replies are forced by the bounds. The [relative menu](../artifacts/pr22-cost/menu/README.md) asks for 65 masks across the current tradeoff range. It uses a different client request and does not need an earlier budget. For the original request, [crediting the old service for supplying that budget](../artifacts/pr22-cost/reuse.md) can change the timing comparison.

The study keeps capture, construction, verification, optimization, fallback and reuse on the bill. The [ledger](../artifacts/pr22-cost/RESULTS.md) includes failed attempts and an [input repeatability failure](../artifacts/pr22-cost/fixed-inputs.md) when the address limit changed. The [reproduction guide](../artifacts/pr22-cost/REPRODUCE.md) separates replay of the recorded decisions from reacquiring operands and measuring new timings. [Scope under C](tc-criteria.md#total-calibration-cost-under-c)
