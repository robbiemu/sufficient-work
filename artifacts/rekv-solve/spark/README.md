# Spark packed-proxy benchmark

The four [prepared inputs](../../kv-summary-sprint/prepare_spark_inputs.py) pin one generated position from PG-19 book 5956 and one from RULER multikey seed 13, each at layer 0 and layer 27. The device was NVIDIA GB10, capability 12.1, with PyTorch 2.11.0+cu130, CUDA 13.0 and Triton 3.6.0. The dense arm forces resident Flash SDPA with native grouped-query attention. Timing arms rotate over the same resident inputs with both CUDA-event and synchronized wall clocks. The receipts include all samples and link each to the source and input digests.

| Kernel | Scope | Measured result |
| --- | --- | --- |
| [Head tiles](fused_proxy_stage.py) | One query head per tile with FP32 proxy operands | Packed proxy was slower than Flash SDPA |
| [Grouped tiles](fused_proxy_grouped.py) | Six heads share each page load with TF32x3 | Median device event times approached Flash SDPA, with wider latency tails |
| [Two-page tiles](fused_proxy_chunks_smoke.py) | Grouped TF32x3 tiles with page weight moments | Slower than Flash SDPA |
| [Four-page BF16](fused_proxy_bf16_chunks.py) | Grouped BF16 tensor core tiles with page weight moments and FP32 accumulation | 379 of 384 paired wins in device and wall measurements |

The [four-page TF32x3 source](fused_proxy_chunks.py) requested 147,456 bytes shared memory against a 101,376-byte limit on GB10 and failed to launch. The successful BF16 variant reconstructs the packed operands, rounds proxy keys, values, and shifted weights to BF16, and combines the per-tile numerators and denominators.

| Four-page BF16, range across four captures | Combined proxy stage | Flash SDPA |
| --- | ---: | ---: |
| CUDA event p50 | 37.024–37.120 µs | 48.768–54.000 µs |
| CUDA event p95 | 39.104–47.680 µs | 50.688–68.224 µs |
| Synchronized wall p50 | 44.488–44.601 µs | 56.168–61.312 µs |
| Synchronized wall p95 | 46.480–57.168 µs | 58.144–75.584 µs |

The worst per-capture fifth-percentile paired headroom was 2.464 µs on the device and 4.128 µs wall. Median headroom was 12–17 µs. The largest normalized L2 error against FP64 on the emitted represented weights was $2.48\times 10^{-7}$, against a separately evaluated rounded proxy it was $2.52\times10^{-6}$, and against exact dense it was 0.046211. Those are replay checks. Timing covers the initial proxy and its weight moments. Certification, exact restoration, final BF16 output, physical traffic, and append need separate measurements.

Recreate the four public inputs with the preceding [summary sprint instructions](../../kv-summary-sprint/README.md). On the supported CUDA environment, pass their directory to the benchmark and select a fresh output file.

```sh
python3 -B artifacts/rekv-solve/spark/fused_proxy_bf16_chunks.py \
  "$inputs" "$out/bf16-proxy.json" --repeats 96 --warmup 16
```

[Four-page BF16 timing and verification receipt](rekv-fused-proxy-bf16-chunks.json)


## Fused guard and exact repair

The [BF16 fused repair](fused_guard_fast.py) evaluates the initial guard and can update its mixed state by restoring a 128-row tile. The K10 run produced bit-identical BF16 words for the adaptive and corresponding fixed arms in all four captures. The arms restored the same single 64 KiB tile in RULER layer 0 and restored zero tiles elsewhere. All 192 head-by-arm output checks passed independent directed dense enclosures. [Timing receipt](rekv-fused-guard-fast-k10.json) · [Independent word audit](rekv-spark-fast-recheck.json)

The paired p95 synchronized wall ratios of the faster row guard with repair versus Flash were 0.952, 0.946, 1.028 and 0.983. Against its matched fixed arm those ratios were all above 1.0. The heavier operator guard had more error headroom and lower speed. The K8 two-repair operator version changed the order and exact byte cost on some cases. It completed its diagnostic test on only two of four captures within the budget. [K8 timing receipt](rekv-fused-guard-fast-k8-two.json) · [K8 word audit](rekv-spark-k8-recheck.json)

These guard kernels use an empirical bound on BF16 Tensor Core accumulation. Their audited outputs verify the captured cases. A portable guard requires a specification-backed arithmetic bound. The [integer MMA proof note](integer-mma-proof-scope.md) gives an exact signed-integer accumulator route with explicit overflow ceilings and lists the additional scaling and exponent bounds it requires.


## Replay of the compact split-reader actions

The [split replay](split_device.py) reads the exact K and V parts selected by the CPU compact reader. It reconstructs the counter-operand proxies, compares the old and new contributions, and writes the compact 4 KiB image with the supplied uncertainty totals. Prepared action lists isolate this phase from LP selection and setup. Separate probes exercise exact K then late V and exact V then late K. Each represented BF16 return is checked against an independent dense enclosure in the replay.

In PG-19 layer 27 with 32-action checkpoints, feedback restored 573,312 logical bytes in two checkpoints versus 589,568 bytes in three for its matched virtual plan. Stronger frozen forecasts also spent 573,312 bytes in two checkpoints. The adaptive exact-read phase took about 0.50 ms at median device time. The FP64 scalar replay with the initial proxy took about 5.83 ms there and native Flash about 0.11 ms. The measurement excludes live selection arithmetic and cache construction. It establishes operation and state-image behavior while leaving the optimized split kernel open. [Replay receipt](rekv-split-device-batch32.json.gz)

```sh
evidence=artifacts/rekv-solve/spark
PYTHONPATH=scripts python3 -B "$evidence/prepare_split_plans.py" "$PWD" "$inputs" "$out/split-plans" \
  --block 32 --mode lpalastn1 --mode lpvlastn1 --mode lpsn1~75 --mode lpslastn1~50
PYTHONPATH=scripts python3 -B "$evidence/split_device.py" "$inputs" "$out/split-plans" "$out/split.json" \
  --raw-dir "$out/split-raw" --repeats 24 --warmup 6
```

The [integer reader](integer/README.md) tests a different representation with documented signed-byte arithmetic and a much faster initial scan. Its strongest fixed forecast matches its feedback order on the frozen decoder panels.
