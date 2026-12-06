# Spark screen for batched shortlist selection

A 128-byte packed shortlist and an 88-byte snapshot of mixed pressures, two masses, two anchor distances and the value scale produce an order of up to sixteen pages. One CTA reads the 216-byte packet and writes 64 bytes of IDs in each arm. The live arm enumerates subsets to find a minimum-cardinality cover under the forecast and ranks the other entries. The fixed timing baseline copies a precomputed sequence through the same interface. Actual page reads and issuance with the directed guard occur outside the timing interval.

The device matched the independent CPU oracle on all 24 synthetic fixtures. Six fixtures and a 32-query mixed batch were timed in a repeated CUDA graph. Fixed p95 was 1.04 µs. The live p95 ranged from 84.80 µs to 1.89 ms. The live CTA used 4,224 bytes of shared memory, 40 registers per thread and zero reported local bytes. The measurement rules out this exhaustive selector as a practical device path at the observed read margins. [Event receipt](spark-screen.jsonl) · [Synthetic manifest](synthetic.json)

```sh
rtk proxy clang++ -O3 -std=c++17 -DCPU_ONLY -ffp-contract=off -x c++ batch.cu -o cpu
rtk proxy ./cpu synthetic.bin
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false \
  -Xcompiler=-ffp-contract=off -arch=sm_121 batch.cu -o batch
rtk proxy ./batch synthetic.bin 20 32
```

The 24 controls cover sparse and dense head deficits, a 1.38e−12 near tie, infeasible covers and partially filled candidate lists. Expected actions live in the input file for the host oracle. The timed device arms receive only the packets. Regenerate the controls with [the Python fixture generator](make_synthetic.py) and the [batched reader sources](../../../directional/resident/README.md) on the Python search path.

The [optimized FP32 selector](optimized/README.md) preserves the measured byte result with fewer operations and a smaller device timing interval.
