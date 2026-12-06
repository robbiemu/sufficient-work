# Resident BF16 attention controls

Each arm takes one BF16 query per head with Q of shape `[1,6,1,128]` and a single shared K/V head of shape `[1,1,T,128]`. The capture already ends at the visible causal position. Each path consumes the current token at the end of the raw suffix and returns six BF16 vectors.

| Arm | Resident representation and attention path |
| --- | --- |
| `flash` | Raw BF16, PyTorch Flash SDPA forced with grouped-query attention enabled |
| `split_raw` | Raw BF16, shared-head Triton split-K scan, then a split merge |
| `packed_fused` | Lossless packed BF16, shared-head Triton split-K scan with in-kernel decode and merge |
| `packed_flash` | Same lossless backing, one K/V unpack launch, then the same native Flash kernel |

The fused paths load each token tile for all six query heads and use BF16 tensor-core operations with FP32 accumulation. Softmax uses FP32 shifted exponentials and the value product uses BF16-rounded weights. The merged vector rounds to BF16. The two fused paths use the same attention source. The native path has its own reduction and rounding order.

The codec packs sign and fraction into a byte per element. It chooses the consecutive exponent range with highest coverage within each sealed tile. The exponent code uses either three or four bitplanes. The last code selects a full eight-bit exponent from the escape stream. One prefix per 32 words and an in-register popcount index that stream. The encoder emits a raw tile when the aligned representation would cost at least as much as raw. This format preserves the original BF16 words, including signs of zero and subnormal values. The raw suffix preserves the visible causal boundary.

The intermediate split buffers and the K/V scratch materialization are recorded separately from the representation bytes. Physical DRAM traffic requires counters. The standalone benchmark can time resident attention with a one-kernel BF16 append, using either eager calls or CUDA-graph replay. With append enabled, each arm stages the pair only into the representation it consumes. Buffer allocation, compression, compilation, graph creation, and independent validation are outside the timed window. Eager event intervals include host dispatch gaps between launches.

The packed GPU decoder and an independent NumPy decoder must reproduce every original K/V word. A preflight append overwrites poisoned K/V rows and verifies the original bits. Lossless unpack followed by native Flash must reproduce the native Flash return word for word. Independent dense validation expands the original Q/K/V words and checks the returned vector for each of the six heads. Directed mode uses exact integer score dots and directed exponential and value bounds.

## Reproduce

On the Spark CUDA environment, pass the prior grouped `.npz` fixtures or use the pinned panel loader. Use the same modes, residency, append boundary, warmup, and device for a candidate comparison.

```sh
controls=artifacts/rekv-engineering/controls
python3 -B "$controls/benchmark.py" "$inputs" "$out/controls.json.gz" \
  --manifest-sha "$manifest_sha" --offsets 0 36 --append --mode graph eager
python3 -B "$controls/verify_controls.py" "$inputs" "$out/controls.json.gz" \
  "$out/controls-directed-audit.json.gz"
```

For grouped fixtures with arrays `q`, `k`, `v`, and `sealed`, omit the panel manifest argument. Pass `--directed` to benchmark and validate in one invocation. Independent replay can also validate the saved timing samples, operand hashes, per-trace byte ledgers, and output words after the GPU run.

## Development replay

The four previously published near-32K PG-19 and RULER fixtures were used for tuning. The frozen settings are three-bit exponent codes and 64 rows per packed tile, 128 rows per raw tile, and four warps for both. The 128-row packed layouts reduced parts of the resident footprint slightly and took longer on these fixtures. The 64-row layout retained 74.8–78.5% of the raw K/V bytes including record alignment, directories, and the exact suffix. FlashInfer and flash-attn were absent from the installed environment.

The final development replay used 48 interleaved measurements and 12 warmups per trace and arm, with an exact two-operand append. PyTorch 2.13.0+cu130 and Triton 3.7.1 ran on NVIDIA GB10. The table gives the range of per-trace percentiles across the four captures. The full receipt also contains eager event and synchronized wall timings. [Frozen receipt](development/frozen.json.gz)

| Arm | Graph event p50, µs | Graph event p95, µs | Graph wall p50, µs | Graph wall p95, µs |
| --- | ---: | ---: | ---: | ---: |
| Native Flash SDPA | 74.912–81.248 | 108.576–116.896 | 81.896–110.369 | 115.232–123.488 |
| Raw split-K | 58.976–78.848 | 96.416–100.480 | 66.128–90.160 | 103.696–107.665 |
| Packed fused split-K | 81.024–85.632 | 85.152–90.304 | 88.488–92.936 | 92.496–97.936 |
| Packed unpack then native Flash | 121.536–128.512 | 137.600–142.464 | 128.360–135.809 | 144.848–149.217 |

In the graph run, the native Flash median was 39.680 µs after raw split-K, whose operand buffers it shares. It was 110.544 µs after packed unpack plus native Flash, which uses a distinct scratch buffer. Cache residency affects this interleaved protocol. The read-only snapshots reported P0 and 2405 MHz SM and graphics clocks at both endpoints, with temperatures of 39 and 40 °C. [Before](development/frozen-before.csv) · [After](development/frozen-after.csv)

GPU unpack reproduced all 33,162,240 stored K/V words. The packed fused return matched raw split-K word for word when the raw arm used the same 64-row split layout. Packed unpack plus native Flash matched native Flash word for word. Independent directed dense enclosures pinned to these same source hashes gave a worst normalized L2 upper bound of 0.001213 across all 96 head-by-arm outputs. [Directed audit](development/frozen-directed.json) · [Pinned dense enclosures](../../kv-summary-sprint/spark-dense-reference.json.gz)

The saved directed audit can be reconstructed without the large captures.

```sh
python3 -B "$controls/verify_controls.py" \
  artifacts/kv-summary-sprint/spark-dense-reference.json.gz \
  "$controls/development/frozen.json.gz" "$out/frozen-directed.json" --pinned-reference
```
