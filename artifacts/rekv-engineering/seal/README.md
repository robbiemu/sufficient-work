# Sealing a K10/V6 tile on the CPU

`NativeSealer` builds a 128-row seal compatible with the K10/V6 integer reader. It retains four Gram powers and uses binary32 for encoding, translated residuals, row bounds and the first Gram. The last three Gram products use binary64 symmetric BLAS. Explicit outward margins cover the binary32 work and both precisions of Gram arithmetic. The [proof](proof.md) gives the arithmetic and storage contracts.

`seal.py` implements the same format in NumPy and exposes cheaper geometry for ablation. The four-power native and NumPy arms matched the reference's selected tiles and BF16 output digests in all 64 sixth-development CPU attention calls. All accepted heads passed the independent directed dense audit. The native score pressure can differ from the reference because the stored bounds and scale endpoints differ.

## Development panel

The panel uses eight prompts, two layers, two KV groups, and offsets 0 and 36 of the sixth capture. Each call has six heads. The restoration order is frozen at the initial check and restores at most four 128-row tiles. The replay records compact pass coverage before the separate dense completion used by the device reader.

| Seal | Groups at 0 reads | Groups at ≤4 reads | Heads at 0 reads | Heads at ≤4 reads |
| --- | ---: | ---: | ---: | ---: |
| Reference four-power | 53/64 | 57/64 | 363/384 | 376/384 |
| Frobenius | 46/64 | 50/64 | 334/384 | 353/384 |
| One Gram, absolute row and column sums | 48/64 | 53/64 | 355/384 | 368/384 |
| One Gram, also allow Gram Frobenius | 48/64 | 53/64 | 355/384 | 368/384 |
| Two powers | 51/64 | 54/64 | 359/384 | 370/384 |
| Three powers | 52/64 | 55/64 | 362/384 | 374/384 |
| Fast four-power NumPy | 53/64 | 57/64 | 363/384 | 376/384 |
| Native four-power | 53/64 | 57/64 | 363/384 | 376/384 |

The largest directed normalized error among native accepted heads after the available restorations was 0.005512. Two packed bytes over the 64 calls differ from the reference encoding. The audited BF16 outputs and all stopping decisions still match. Most acceptance losses from looser geometry occur in layer 0, group 0.

The reference accepts 61 groups at budget eight and 63 at budget sixteen with initial or refreshed ranking. Among the seven reference failures at budget four, PG-19 test 26239 offset 0 passes in 11 initial-ranked or 10 refreshed reads. Its offset 36 still has one rejected head after sixteen reads under either ranking. The remaining five cases come from RULER seed 32 offsets 0 and 36, seed 34 offsets 0 and 36, and seed 35 offset 0. Their pass counts are 7, 8, 6, 9, and 6 reads respectively under either ranking.

## Install at a tile boundary

Call `NativeSealer(library)(k_words, v_words)` on complete tiles with shape `(tiles, 128, 128)` and dtype `uint16`. The returned fields match the existing reader. Each tile has two packed bytes per cell, four BF16 header rows, and ten FP32 geometry fields per 32-row page. `merge_scales` takes the seal and lower/upper value endpoints for the rest of this KV group. It returns `(U, V_star, tolerance_upper)` in reader order. Keep the raw BF16 backing and publish the candidate fields and merged scales together on the reader's ordered stream before making the tile visible as sealed. If sealing or scale validation rejects an input, keep the raw tile available for the checked path.

## Reproduce on macOS arm64

The benchmark used Python 3.9.6, NumPy 2.0.2, and Accelerate BLAS on macOS arm64. It times 30 balanced repetitions on three tile positions for each of the four workload/layer pairs, for 360 samples per arm. The work includes CPU input admission, encoding, packing, certificates, and completed group scale validation. Device upload and dynamic cache dispatch sit outside this timed boundary.

| Seal | Median µs per tile | p95 µs per tile |
| --- | ---: | ---: |
| Reference four-power | 1,953.73 | 2,223.61 |
| Frobenius | 350.23 | 402.82 |
| One Gram, absolute row and column sums | 419.10 | 488.53 |
| One Gram, also allow Gram Frobenius | 445.27 | 493.99 |
| Two powers | 502.15 | 564.76 |
| Three powers | 554.52 | 622.27 |
| Fast four-power NumPy | 609.62 | 694.63 |
| Native four-power | 210.12 | 250.84 |

The native median is 9.30× faster and amortizes to 1.64 µs per row for one KV group. Across the four workload/layer pairs, individual medians ranged from 208 to 216 µs. These are CPU seal measurements on the development host.

From the repository root, set `REKV_SIXTH_DIR` to the pinned sixth capture directory and run the following commands.

```sh
REKV_SEAL_LIB=/tmp/librekv_seal.dylib
rtk proxy clang -std=c11 -O3 -ffp-contract=off -fno-fast-math \
  -Wall -Wextra -Werror -DACCELERATE_NEW_LAPACK -dynamiclib \
  artifacts/rekv-engineering/seal/seal_native.c -framework Accelerate \
  -o "$REKV_SEAL_LIB"
rtk proxy python3 -B artifacts/rekv-engineering/seal/check_seals.py --native "$REKV_SEAL_LIB"
rtk proxy python3 -B artifacts/rekv-engineering/seal/replay.py "$REKV_SIXTH_DIR" \
  --audit --native "$REKV_SEAL_LIB" > seal-replay.jsonl
rtk proxy python3 -B artifacts/rekv-engineering/seal/profile.py "$REKV_SIXTH_DIR" \
  --native "$REKV_SEAL_LIB" > seal-profile.jsonl
```

The replay verifies sixth manifest SHA-256 `460f30a4c6c5bb6230a3010159fb5f980506dc77def9b96b7abc117530461a76` and every loaded capture file. The native backend is verified with Accelerate on the host above. A library linked with another CBLAS implementation needs the same round-to-nearest Gram contract and its own platform verification.

## Complete slope-scaled layout

Use `NativeSealer(library, slope=True)` for the fixed reader's optional slope guard. It calls `rekv_seal_tiles_slope` and stores the slope-scaled maximum row norm and operator bound in metadata rows 10 and 11. This adds 32 bytes per tile for a total of 192 geometry bytes and 33,984 bytes for the packed payload, affine headers, and page geometry. The ordinary `rekv_seal_tiles` symbol and Python default serve the original ten-field layout. For mixed caches, supply zero in the two extra rows for raw pages and publish all twelve rows for each new sealed page.

The native path reconstructs the exact proxy in binary64, forms the normalized residual using a binary64 reciprocal per key channel, and narrows it to binary32. Exact power-of-two scaling and a bounded truncation put each page on the original geometry lattice, so it reuses the same four-power norm code. On the sixth panel, the stored slope bounds were at most 0.00327% and 0.01566% above the original FP64 row and four-power operator bounds for the same native codec. The legacy fields and payload match byte-for-byte between the two native entry points on the boundary fixtures. The current wrapper also loads the earlier native library in the default configuration.

The separate slope replay mirrors the reciprocal query codes, wider guard, and one parallel wave with a budget of eight on the same 64 sixth-development calls. The reference and native layouts each pass 54 calls and 368 heads initially. With 80 tile restorations across the ten remaining calls, both pass all 64 calls and 384 heads. The ordered restoration lists and BF16 output digests match for every call. All accepted heads pass the independent directed dense audit, with maximum normalized error 0.005512.

| Seal, measured together | Median µs per tile | p95 µs per tile |
| --- | ---: | ---: |
| Reference ten fields | 1,926.81 | 2,202.98 |
| Reference with slope fields | 2,287.40 | 2,662.71 |
| Native ten fields | 198.56 | 253.68 |
| Native with slope fields | 242.12 | 302.05 |

This is a 9.45× reduction for the complete layout, or 1.89 µs per row for one KV group. Both reference and native timings include constructing the extra page geometry, and use the same host and balanced 360-sample schedule described above. The slope replay uses CPU reductions. The existing GPU timing receipts correspond to the reference seal.

After building the native library above, run the slope checks and measurement with the same capture directory.

```sh
rtk proxy python3 -B artifacts/rekv-engineering/seal/check_seals.py \
  --native "$REKV_SEAL_LIB" --slope
rtk proxy python3 -B artifacts/rekv-engineering/seal/profile.py "$REKV_SIXTH_DIR" \
  --native "$REKV_SEAL_LIB" --slope > seal-profile-slope.jsonl
rtk proxy python3 -B artifacts/rekv-engineering/seal/slope_replay.py "$REKV_SIXTH_DIR" \
  --native "$REKV_SEAL_LIB" > seal-replay-slope.jsonl
```

## Spark CPU and GPU checks

The same 360-sample complete-layout profile on the Spark arm64 CPU took 1,826.0 µs median with the reference and 299.9 µs with the native seal linked to single-thread OpenBLAS 0.3.26. Native p95 was 304.6 µs. The reference-BLAS build had a 944.5 µs median. Both native libraries passed the independent boundary checks. The OpenBLAS build also reproduced the timed BF16 outputs on all 64 seventh-panel groups through the public reader API. These CPU timings cover preprocessing and exclude transfer to the device. [OpenBLAS CPU samples](results/spark-openblas-seal-profile.jsonl.gz) · [Reference-BLAS CPU samples](results/spark-seal-profile.jsonl.gz) · [M3 Max complete-layout samples](results/seal-profile-slope-verified.jsonl.gz) · [Seventh-panel native read](../panel/results/heldout-native-reader.jsonl.gz)

Use the OpenBLAS CBLAS headers and library on arm64 Linux. The profiled build used the Ubuntu pthread package and `OPENBLAS_NUM_THREADS=1`.

```sh
rtk proxy cc -std=c11 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror \
  -fPIC -shared artifacts/rekv-engineering/seal/seal_native.c \
  -lopenblas -lm -o "$REKV_SEAL_LIB"
rtk proxy env OPENBLAS_NUM_THREADS=1 "$cuda_python" -B \
  artifacts/rekv-engineering/seal/check_seals.py --native "$REKV_SEAL_LIB" --slope
rtk proxy env OPENBLAS_NUM_THREADS=1 "$cuda_python" -B \
  artifacts/rekv-engineering/panel/verify_reader.py "$capture" \
  --manifest dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b \
  --seal-lib "$REKV_SEAL_LIB" --dense-lib "$out/libnatural.so" --all
```
