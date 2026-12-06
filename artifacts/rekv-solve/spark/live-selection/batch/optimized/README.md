# Bounded FP32 batched selection on Spark

The live selector builds a greedy cover and tries at most two passes of improving one-page swaps. It tests one smaller cover after removing one page. Only the proposed order uses FP32. The exact-stage directed guard still authorizes each BF16 output. The CUDA benchmark takes the same 216-byte input and returns the same 64-byte result as the exhaustive device screen. The fixed device baseline copies its precomputed order. [Shared byte replay](../../../../directional/resident/fifth/README.md)

Spark matched all 24 independent Python orders. The full-tail live selector took 2.20–11.88 µs at p95 on six individual synthetic decision states. The mixed 32-query batch took 11.95 µs. Fixed copy took about 1 µs. The live CTA used 1,104 bytes of shared memory and 39 registers per thread, with zero assigned local bytes. The timed stage includes the proposal and its input and output operations. Fetching exact pages and applying the directed guard are separate. [Full-tail receipt](swap-spark.jsonl)

The shorter-tail variant re-ranks at most two additional entries after the multihead cover, then follows packet order. It took 2.20–10.52 µs per individual synthetic fixture and 10.57 µs for the mixed batch. All 24 fixtures matched. On 256 earlier file-backed comparisons and 64 fifth-panel active groups it reproduced every issued page and charge. Later unopened IDs often differ. [Shorter-tail receipt](two-tail-spark.jsonl)

## Reproduce

Run the Python oracle from the checkout root with the same replay environment. Run the CUDA commands in a scratch copy of this directory on Spark.

```sh
rtk proxy python3 -B artifacts/rekv-solve/spark/live-selection/batch/optimized/verify_fixtures.py
rtk proxy clang++ -O3 -std=c++17 -DCPU_ONLY -ffp-contract=off -x c++ swap.cu -o cpu
rtk proxy ./cpu synthetic-swap-python.bin
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -arch=sm_121 swap.cu -o swap
rtk proxy ./swap synthetic-swap-python.bin 30 64
rtk proxy patch -p0 -o swap_two.cu -i two-tail.patch
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -arch=sm_121 swap_two.cu -o swap_two
rtk proxy ./swap_two synthetic-two-tail-python.bin 30 64
```
