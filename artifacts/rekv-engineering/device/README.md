# Fixed signed-INT8 attention on Spark

`FixedReader` serves one group of six BF16 query heads with head dimension 128 and up to 65,536 visible key–value rows. It reuses the integer proof’s K10/V6 packed producer and exact-suffix kernel. The first check freezes an order of the sealed tiles using their initial certificate contributions and the initially failing heads. The device restores exact tiles in that order and checks the resulting mixed state after each restoration. `ordering="refresh"` is the matched ablation that reranks from the mixed state after each restoration.

The reader uses runtime group scales and checks the current query against the finite BF16 magnitude and lattice contract by inspecting its words. The represented BF16 result and the guard use the same stored pivot factors and denominator. The inherited mixed-reader proof allows independent denominator reductions, so sharing the checked denominator satisfies its arithmetic bounds. A pressure in the closed interval from zero to the downward-rounded `PASS` certifies the corresponding returned head. Residual metadata and exact backing must agree with the visible operands. The row count, tile count and sealed boundary are fixed at construction, while `q`, `geometry` and `scales` may be refreshed in place before a launch. Keep inputs and scratch on one ordered stream during each launch. [Mixed-reader proof](../../rekv-solve/spark/integer/proof.md) · [Checked dense proof](../arithmetic/proof.md)

The checked dense branch runs only for heads with a failing compact pressure. Unsupported heads produce a NaN vector and infinite pressure. `launch()` writes the resident `out` and `pressure` while `initial_pressure`, `compact_pressure`, `plan`, `selected` and `checks` expose the decisions. The static graph launches the capped schedule and its kernels skip inactive exact work. `ConditionalGraph` also skips those launches using a CUDA WHILE node and puts dense fallback behind its own IF node. Graph conditions are computed from the current query's pressure on the GPU. [CUDA 13 conditional graph documentation](https://docs.nvidia.com/cuda/archive/13.0.2/cuda-c-programming-guide/index.html)

`ParallelReader` uses the static graph to restore a whole frozen prefix concurrently when the initial guard fails. Its `one_then_parallel` schedule checks one exact tile before issuing the remaining wave. Each completed wave has its own actual mixed-state check. A full eight-tile wave reads 512 KiB of logical exact K/V per group. Six CTAs request each selected tile, one per head, for up to 3 MiB of raw K/V load demand before cache reuse. These are logical counts. The backing copy and the compact cache are both resident in these runs.

`PackedVariantReader` and `PackedVariantSequentialReader` share the optional producer while retaining the above schedules. Its independently selectable flags use one FP32 reciprocal per head and tile for query codes, add a slope-scaled key residual bound, or extend the packed radius check to two. The slope option adds two outward geometry fields per page, or 32 bytes per sealed tile. The sixteen hard sixth-panel CPU replays passed within eight sequential restores with the slope and wider options together. [Optional arithmetic proof](packed-guard-proof.md) · [Slope-scaled replay](../bounds/slope_scaled.py)

## Four installed pilot captures

The historical graph replay on NVIDIA GB10 reproduced 40.05–46.16 µs median CUDA-event time for the existing one-attempt fixed schedule and 66.85–75.25 µs for forced native Flash. This historical device-launch schedule excludes fallback. [Replay receipt](spark-baseline.json.gz)

The full conditional smoke on RULER layer 0 checked the initial output, restored tile 186 and checked the mixed output. Its BF16 words matched the historical fixed return. The same graph accepted a finite off-grid query through the checked dense branch and rejected a query with a NaN. Sixteen interleaved warm samples gave medians of 62.78 µs for Flash, 66.62 µs for the four-attempt static graph and 74.19 µs for the four-attempt conditional graph. The conditional graph did more scheduling work on this repair path. [Smoke receipt](ruler-initial-smoke.jsonl)

The four-tile parallel wave took 59.84–62.27 µs at median warm event time on the three pilots that passed immediately and 73.58 µs on RULER layer 0. The one-then-parallel wave restored only tile 186 in RULER and reproduced the original words on all four pilots. The full parallel wave restored four tiles there and altered 70 output words, with every returned head still inside its independent directed enclosure. [Parallel receipt](pilot-parallel-cap4.jsonl.gz) · [One-then-parallel receipt](pilot-one-then-parallel-cap4.jsonl.gz)

On the RULER layer 0 pilot with all three packed options enabled, the device tape matched 192,000 signed score accumulators, 192,000 weight-code envelopes and 192,000 signed value accumulators. The packed PTX used 48 signed-integer MMA instructions, eight unflushed exponential instructions, and zero floating MMA or FTZ instructions. The eight-tile return passed all six independent directed checks. [Packed-options tape receipt](ruler-tight-reciprocal-tape.jsonl)

## Sixth-panel development screen

These are median CUDA-event microseconds from 20 paired replays per case, with the staged final BF16 append included. The scrub is a 64 MiB CUDA buffer write before each timed graph. The hard pair is RULER seed 32, layer 0, group 0, at offsets 0 and 36. The benign pair is PG-19 book 26239, layer 27, group 0, at the same offsets. Both hard pairs passed with two actual checks and no fallback for cap eight and cap twelve. The benign pair passed at the initial check.

| Cases and cache state | Parallel cap eight | Split raw | Fused lossless packed | Native Flash |
| --- | ---: | ---: | ---: | ---: |
| Hard, warm | 64.29–64.86 | 21.33–21.76 | 41.95–42.10 | 39.06–39.22 |
| Hard, after scrub | 112.26–113.94 | 111.87–112.30 | 106.75–107.54 | 126.48–127.26 |
| Benign, warm | 48.06–48.10 | 21.02–21.15 | 41.94–42.00 | 39.33–39.57 |
| Benign, after scrub | 90.74–92.00 | 112.00–112.18 | 98.91–100.38 | 127.87–128.40 |

The eight-tile wave removed the one-head dense fallback observed on both hard queries with the sequential cap of four. Cap twelve took 68.05–68.38 µs warm and 114.85–116.62 µs after the scrub. The wave remained slower than all warm controls on these cases. [Hard cap eight](sixth-hard-parallel-cap8.jsonl.gz) · [Hard cap twelve](sixth-hard-parallel-cap12.jsonl.gz) · [Benign cap eight](sixth-benign-parallel-cap8.jsonl.gz)

## Reproduction

Run from the repository root on CUDA with BF16-capable PyTorch and Triton. The receipts used CUDA 13.0, PyTorch 2.13.0+cu130, Triton 3.7.1 and GB10 compute capability 12.1. Replace `inputs`, `out` and `sixth` with local paths to the four prepared Spark captures, a scratch directory and the sixth capture bundle. Supplying `--referencedir` with the historical raw replay directory adds the bitwise comparison.

```sh
device=artifacts/rekv-engineering/device
integer=artifacts/rekv-solve/spark/integer
export PYTHONPATH="scripts:$integer/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$integer/integer_timing_graph.py" "$inputs" "$out/baseline.json" \
  --bits 10 --repairs 1 --cuda-graph --repeats 48 --warmup 12
nvcc --cudart shared -shared -Xcompiler=-fPIC -Xlinker=-rpath \
  -Xlinker=/usr/local/cuda/lib64 -arch=sm_121 "$device/conditional.cu" -o "$out/conditional.so"
python -B "$device/smoke.py" "$inputs/ruler-L0-g1.npz" \
  --conditional "$out/conditional.so" --mutate-q --no-tape --repeats 16 --warmup 5
python -B "$device/smoke.py" "$inputs" \
  --schedule parallel --no-tape --repeats 24 --warmup 8
python -B "$device/smoke.py" "$inputs" \
  --schedule one_then_parallel --no-tape --repeats 24 --warmup 8
python -B "$device/smoke.py" "$inputs/ruler-L0-g1.npz" \
  --schedule parallel --reciprocal --slope --wider --budget 8 --repeats 16 --warmup 5
```

The sixth-panel receipts used the same paired runner and controls as the panel study. The development run supplied the wave reader through the runner's constructor. For the cap-twelve receipt change `--budget 8` to `--budget 12`. For the benign receipt change `--start 32` to `--start 4`.

```sh
export PYTHONPATH="artifacts/rekv-engineering/panel:$device:$PYTHONPATH"
python -B -c 'from functools import partial; import benchmark; from parallel_reader import ParallelReader; benchmark.FixedReader = partial(ParallelReader, schedule="parallel"); benchmark.main()' \
  "$sixth" --manifest 460f30a4c6c5bb6230a3010159fb5f980506dc77def9b96b7abc117530461a76 \
  --append --start 32 --limit 2 --budget 8 --repeats 20 --warmup 6
```
