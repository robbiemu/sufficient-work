# Fused checkpoint and live selection on Spark

One CTA forms the last 4 KiB compact checkpoint from the already-issued K/V correction and selects up to two page transitions. The fixed CTA follows the same compact-state update and copies its initial-only action list. The staged arms form the same checkpoint in Triton and launch selection separately. The pool-of-eight specialization enumerates the same 277 legal empty, single, and distinct-page pair choices as the general implementation. A short-state sensitivity stages six pairs of masses and projected risks along with their slack and cap terms in 96 B, derived from the existing full image.

On the four previously pinned public decoder captures, one passed the initial guard and three needed a late decision. All 14 synthetic fixtures and the three live output lists matched their independent action checks. The compact image also matched across the fused and staged paths. The actual next batches passed the directed guard and used the same operand bytes in each fixed/live pair. [Action and timing receipt](fused-short.json)

The paired p95 premium of fused live over fused fixed was 2.61–2.75 µs on the three public decisions. When the guard quantities were already available in a 96 B record, the paired p95 premium was 2.11–2.27 µs. The short live selector used 1.16–1.19 µs less than the full-vector live selector in that sensitivity. Projection production is outside the short timing. The receipt also times the final, already-issued, exact K/V correction in each arm. Selection remains a floating forecast. The existing directed CPU guard authorizes the tested outputs. These measurements price the final-prefix stage. [Projection agreement check](check_projection.py)

## Reproduction

Use the same project source tree, CUDA 13 Torch/Triton environment, and four authorized inputs described for the [split-device replay](../README.md). The project import path must expose both the existing live selector and the split-device module.

```sh
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false -arch=sm_121 \
  -DREKV_SPECIALIZE_POOL8 -shared -Xcompiler=-fPIC fused_terminal.cu -o fused_short.so
rtk proxy env PYTHONPATH="$live:$split_device_directory" python -B public_fused.py \
  "$project" "$inputs" fused-short.json --library ./fused_short.so \
  --controls --real-delta-timing --short-timing
```
