# Matched SmolLM3 64K Metal pilot

SmolLM3 PG-19 layer 17, KV group 0 and its four query heads were measured at three chronological positions. Each of 24 paired rounds reconstructed the owner's cache from the 65,089-row cold input, appended all intervening rows, and ran the warm query immediately before the third seal and the query that published that seal. The owners alternated first position across rounds. One discarded round warmed the Metal pipeline, codecs and page cache. The phase names refer to logical cache construction and publication.

| Offset and phase | Rows / sealed tiles / suffix | Complete p95 ms | Rolling p95 ms | Rolling faster, paired | Median paired rolling minus complete ms |
|---|---|---:|---:|---:|---:|
| 0 cold | 65,089 / 508 / 65 | 1,512.94 | 1,965.40 | 0/24 | +447.11 |
| 382 warm | 65,471 / 510 / 191 | 536.46 | 536.23 | 8/24 | +5.75 |
| 383 seal | 65,472 / 511 / 64 | 533.26 | 541.66 | 8/24 | +0.35 |

Every p95 uses order statistic 23 of 24. The elapsed interval starts before the actual writer operation and ends once the final directed error check has accepted the emitted FP32 words. The individual writer and reader quantiles are available separately. At warm 382 the two marginal p95 values differ by 0.24 ms. The candidate's paired median there is 5.75 ms slower. Cold publication took 1,428.79 ms at p95 for rolling and 979.79 ms for complete. Single-tile publication took 3.06 ms and 2.08 ms, respectively.

## Measurement boundary

The writer reads source BF16 rows through bounded positional reads, builds the same lossless Deflate key format for each owner, maintains a raw ring of 256 key/value pairs, and republishes both directories at a seal. The reader receives only those directories, the chosen owner's packed banks, the query and the visible suffix. The complete writer constructs and compares the original row-interleaved record, two separately framed banks, and the joined record for every tile. Its one-offset-per-tile directory selects both separately framed banks on all 511 tiles. The candidate publishes separate prefix/refinement offsets plus its compact 784-byte certificate per tile. Its live gate runs newest first with archived outward weight and error intervals. A running SHA-256 over actual Boolean decisions verifies the reverse scan with constant decision-recording storage.

An Objective-C bridge drives one Metal compute kernel on the Apple M3 Max. Each of eight reused shared slots takes up to 128 rows of decoded FP32 values and four sets of FP32 weights from the live host interval calculation. The GPU performs the per-tile weighted dot and the coarse centroid correction when selected. At offset 382 the 191-row suffix occupies two GPU slots; the host interval and reference reduction use the complete suffix as a single block. Each call synchronizes 64 command buffers. The host accumulates the returned FP32 partial vectors in binary64, divides them by the nominal denominator and emits FP32. Every arm also pays for an independent binary64 reference numerator. Its directed residual against the *actual* FP32 words enters the final certificate. For complete this passes through the archived factor of 1.049 and its 0.049 original-value error allowance. A serving retry path for failed FP32 checks, autoregressive feedback, fused GPU codecs and model-level throughput fall outside the measured calls.

All six binary64 reference output hashes and per-head bounds match the frozen receipts exactly. The three freshly decided masks omit 338, 359 and 509 refinements and match their complete frozen bit patterns. All matched query byte components and physical cache capacities agree. A separate dense CPU observer on original BF16 data measured FP32 weighted-RMS error at most 0.620% across the sampled heads. The maximum directed FP32 bounds at offsets 0, 382 and 383 were 4.04935%, 4.37158% and 2.47329% for rolling, and 4.90002% or less for complete. Untimed BF16 rounding of the same device path certifies for rolling at all three offsets and for complete on the first two. The complete seal BF16 bounds are 5.01416%, 5.00624%, 5.03043% and 4.96571%. All timed arms emit FP32 under the same 5% contract.

## Bytes and workspace

| Offset | Complete packed reader B | Rolling packed reader B | Complete explicit shared exchange B | Rolling explicit shared exchange B |
|---|---:|---:|---:|---:|
| 0 | 17,899,136 | 16,907,136 | 35,411,460 | 35,584,516 |
| 382 | 18,033,792 | 16,957,056 | 35,619,312 | 35,803,120 |
| 383 | 18,003,840 | 16,309,376 | 35,619,840 | 35,880,448 |

Packed reader bytes count the actual source record spans and the frozen aligned certificate/directories/suffix ledger. Explicit shared exchange counts one host write of each input weight, value, center and shape plus one readback of each GPU partial result. It is a payload count on unified memory. The GPU and CPU caches can serve repeated loads, and OS- or device-level DRAM counters were unavailable. The code also records zlib call/input/output totals, synchronization wall time, GPU command timestamps, CPU stages and logical payload reads by the duplicate host numerator. At warm 382 that numerator consumes 69,137,376 bytes of nominal FP64 weight/value operands. The archived writer ledger is recorded separately from the writer's actual raw fixture reads and ring writes. The Python writer rebuilds flat directories from its tracked offsets and retains additional allocation capacity.

At seal 383, 509 skipped refinements save 1,694,464 source bytes. All 511 value prefixes use Deflate and every refinement is raw. Both readers consequently inflate 1,022 frames to 12,901,262 bytes, stage 33,521,664 bytes of FP32 values, and read back 1,048,576 bytes of partial results. The candidate additionally stages 260,608 bytes of centroids. The sampled result gives no repeatable warm/seal latency advantage for this implementation and does not earn a feedback continuation. A fused decoder and directed guard would need a new matched timing result.

Fixed shared Metal buffers request 561,184 bytes. The Metal allocator reports 1,032,192 bytes. An untimed warm `tracemalloc` pass on top of the live writer observed an additional 803,295 bytes for the rolling query and 802,075 bytes for complete. This includes Python and NumPy tracked allocations through diagnostic serialization. The runtime, driver, OS page cache, untracked native allocations and on-chip scratch have separate accounting. The respective traced live writer allocations before that query were 19,625,411 and 18,921,939 bytes, including the raw ring and Python directory state. Physical archived capacities at the same offset are 18,437,760 and 18,033,792 bytes.

## Reproduction

Use the pinned PR checkout `0fe489fd2f3bea791e9d3ffec4b6efe502b0a82a`, the SmolLM3 PG-19 64K capture containing `layer_17.npz`, the macOS Python environment with NumPy 2.5.5 and zlib 1.2.12, full Xcode, and an Apple Metal device available to the process. Set `K_PILOT_REPO` to that checkout, `K_PILOT_CAPTURE` to the case directory, `K_PILOT_STATE` to writable scratch and `PILOT_PYTHON` to the Python executable. Export the three `K_PILOT_*` settings and run the commands from a scratch copy of the device source directory. The archive checks the capture SHA-256 before deriving the raw fixture. [Capture recipe](../../rolling-generalization/capture/README.md)

```sh
rtk proxy xcrun clang -O3 -fobjc-arc -dynamiclib -framework Foundation -framework Metal tile.m -o tile.dylib
rtk proxy "$PILOT_PYTHON" -B packed.py --rounds 1 --prepare-input --output "$K_PILOT_STATE/writer.json"
rtk proxy "$PILOT_PYTHON" -B integrated.py --reps 24 --output "$K_PILOT_STATE/integrated.json"
rtk proxy "$PILOT_PYTHON" -B integrated.py --scratch-only --output "$K_PILOT_STATE/scratch.json"
rtk proxy "$PILOT_PYTHON" -B verify.py "$K_PILOT_STATE/integrated.json" "$K_PILOT_STATE/verified.json" --writer "$K_PILOT_STATE/writer.json"
```

The published writer takes explicit repository and capture paths. Its two path defaults were the only source changes after timing. The measured writer source had SHA-256 `861a8517d93bfa2499a1171022f64af520361d32f9f64bec2528c4639424f0b1`. The integrated run reads no frozen query outputs or decisions. The checker uses the archived layer receipts afterward. `integrated.json` retains the 144 timed observations, emitted FP32 words, optional BF16 words, and independent binary64 reference bytes for each phase and owner. `verified.json` records source hashes, all numerical and byte checks, per-component timing and paired statistics. `scratch.json` records the separate allocation profile. Wall times depend on the machine and load. [Paired measurements](integrated.json.gz) · [Matched replay checks](verified.json.gz) · [Writer](writer.json) · [Workspace](scratch.json) · [Independent review](../review/README.md#device-reader)
