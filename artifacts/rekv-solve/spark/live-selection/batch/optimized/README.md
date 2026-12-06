# Bounded FP32 batched selection on Spark

The frozen selector builds a greedy cover, tries at most two passes of improving swaps, then attempts one smaller cover. If that attempt succeeds, the smaller cover is used. The full-order variant ranks all remaining pages. With multiple active heads, the shorter variant ranks at most two pages after the cover and follows packet order for the rest. The proposal uses FP32. The separate directed guard authorizes each BF16 output. [Charged byte replay](../../../../directional/resident/fifth/README.md)

## Single-shrink correction

The native CPU and CUDA paths originally repeated successful shrinks. The original 24 fixtures missed the discrepancy. The new synthetic six-head, sixteen-page fixture has a nine-page cover after the first shrink, and a second shrink can bring it down to eight. The old CPU selector returned page 13 at slot 5, where the frozen order puts page 7. Both corrected variants match every entry in the frozen Python orders on the 24 original fixtures and the new case, on CPU and CUDA. The fixture is built with the production encoder. The CPU comparisons now run in CI. [Fixture generator and oracle](verify_fixtures.py)

## Corrected Spark measurements

These are p95 proposal times in microseconds on NVIDIA GB10 with CUDA 13.0. Each run uses 30 samples of a 64-launch CUDA graph. The mixed batch repeats the original fixture set to fill 32 query groups. Each proposal reads its 216-byte input and writes a 64-byte page order. Exact page fetches and the output guard have separate costs.

| Native variant | Six timed individual states | Mixed batch of 32 | New shrink regression, one group |
| --- | ---: | ---: | ---: |
| Full order | 2.18–12.10 | 12.17 | 13.16 |
| Two ranked pages after the cover | 2.18–11.48 | 10.49 | 11.54 |
| Fixed copy | About 1.00 | About 1.00–1.02 | About 1.00 |

Both variants used 1,104 bytes of shared memory per block and 39 registers per thread, with zero assigned local bytes. [Full run](single-shrink/full-spark.jsonl) · [Shorter run](single-shrink/two-tail-spark.jsonl) · [Regression, full](single-shrink/regression-full-spark.jsonl) · [Regression, shorter](single-shrink/regression-two-tail-spark.jsonl) · [Device and compiler](single-shrink/device.txt)

The [earlier full](swap-spark.jsonl) and [earlier shorter](two-tail-spark.jsonl) receipts preserve the timings from the [native revision with repeated shrinking](https://github.com/robbiemu/sufficient-work/blob/8d78dd9f905dfb43501cac62c1177965d225de30/artifacts/rekv-solve/spark/live-selection/batch/optimized/swap.cu).

## Local decoder replay

Both corrected CPU selectors matched their Python orders at all 46 live decisions on the pinned fifth panel. A fresh file-backed replay used the corrected shorter native order. All 64 active groups matched the frozen Python receipt, including issued pages, coefficient reads, fallback, guard bounds and charges. The largest issued normalized bound was 0.049994. Rebuilding the matched-fallback comparison also reproduced the saved ledger byte for byte. Only synthetic inputs went to Spark. [Native replay check](single-shrink/fifth-native-replay.json) · [Read comparison](../../../../directional/resident/fifth/README.md)

## Reproduce

From the checkout root, set `out` to a scratch directory. Generate the synthetic regression and copy the sources and original fixtures there.

```sh
src=artifacts/rekv-solve/spark/live-selection/batch/optimized
rtk proxy python3 -B "$src/verify_fixtures.py" --regression-dir "$out"
rtk proxy cp "$src"/swap.cu "$src"/bench.inc "$src"/exp2.inc "$src"/two-tail.patch \
  "$src"/synthetic-swap-python.bin "$src"/synthetic-two-tail-python.bin "$out"
```

Run these commands in the scratch directory. The CPU-only builds compare output orders. The CUDA builds repeat the CPU comparisons, check both kernels on the device, and time the proposals.

```sh
rtk proxy patch -p0 -o swap_two.cu -i two-tail.patch
rtk proxy c++ -O3 -std=c++17 -DCPU_ONLY -ffp-contract=off -x c++ swap.cu -o cpu
rtk proxy c++ -O3 -std=c++17 -DCPU_ONLY -ffp-contract=off -x c++ swap_two.cu -o cpu_two
rtk proxy ./cpu synthetic-swap-python.bin
rtk proxy ./cpu single-shrink-full.bin
rtk proxy ./cpu_two synthetic-two-tail-python.bin
rtk proxy ./cpu_two single-shrink-two-tail.bin
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -arch=sm_121 swap.cu -o swap
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -arch=sm_121 swap_two.cu -o swap_two
rtk proxy ./swap synthetic-swap-python.bin 30 64
rtk proxy ./swap single-shrink-full.bin 30 64
rtk proxy ./swap_two synthetic-two-tail-python.bin 30 64
rtk proxy ./swap_two single-shrink-two-tail.bin 30 64
```

To repeat the local decoder check, use the pinned capture and price table from the [fifth-panel instructions](../../../../directional/resident/fifth/README.md). From the checkout root, set `capture` to that BF16 directory, `prices` to its price table and `out` to the local directory containing the two CPU binaries. The replay uses NumPy 2.2.6 and SciPy 1.15.3.

```sh
bench=artifacts/rekv-solve/spark/live-selection/batch/optimized
rtk proxy env VECLIB_MAXIMUM_THREADS=1 python3 -B "$bench/check_decoder_replay.py" \
  "$capture" "$prices" "$out/cpu" "$out/cpu_two"
```
