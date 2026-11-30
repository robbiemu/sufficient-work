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
