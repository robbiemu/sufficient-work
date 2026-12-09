# Independent check of the packed reader on growing prefixes

The packed reader reproduced the four published growth snapshots byte for byte. Every returned FP32 component had the expected bit pattern, every head stopped at original level 13, and every selected original mark matched the completed reference clock forest. The native forced dense replacement also reproduced byte for byte.

The checkout was `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`. I compared the K and K3 criteria with the submitted code and receipts. The replay and reviewer instrumentation wrote only to the scratch directory that contains this review.

## Evidence revisions

| Input or output | SHA-256 |
| --- | --- |
| `packed_growth.py` | `b739e1ffdbc69e88add2565cf2263ad1751434ed149d17535b911a2b2c70f549` |
| `packed_root.py` | `24271c8440c0f12396660fa78a945b201ff49132336d2e96f5833796a1707de6` |
| `packed-growth.json` and fresh `growth.json` | `c5c3b37835a8841bfb1db4cae07adbd2a9d4d94305f13a7c5636110d4a7d6510` |
| `65536-all-packed.json`, archived and fresh | `4014913be4ad14291101053235e6ad4cee8984b0f70f296a54dbc6cdf5a389e4` |
| `growth_fixture.py` | `8b87340039147e354d2e77dbdd8c13b22a1e3c99246f23a601ebe8da4e8f111c` |
| `receipts/growth.json` | `454451d7ef00603e1a5e399f0fa27643047fcfa56fc53d6ba04812d5fdeeaa91` |
| `growth.md` | `d14b6d237edd3f4c6daf893aea8af78b84df1c6b6097e6062a8001f2c0fb8bf7` |

## Decisions and charged backing

| Sealed rows | Sealed rows unopened | Lazy clock nodes visited | Packed K per query | Ideal fused K publication |
| ---: | ---: | ---: | ---: | ---: |
| 8,192 | 424 | 15,539 | 2,833,792 | 2,977,152 |
| 16,384 | 8,616 | 15,547 | 2,833,792 | 5,083,008 |
| 32,768 | 25,000 | 15,553 | 2,833,792 | 9,294,720 |
| 65,536 | 57,768 | 15,563 | 2,833,792 | 17,718,144 |

Each row is a separate fresh publication on a nested prefix of one constructed BF16 sequence. The four exactly representable queries are `8 e_h` before scaling. The 64 new suffix rows tie at the maximum, so address `m` is the first winner for every head. Every positive historical key is in the 7,768 retained addresses. All unopened keys are zero and have the same Fourier phase. The values include both signs of the 17th coordinate. The first negative value occurs at address 205, and a negative value first occurs among unopened addresses at the 16,384 snapshot. The four output vectors at every checkpoint were exactly positive FP32 `e_16` with zero-based coordinates. Their concatenated SHA-256 is `af0c7f3ad9fab909e5b3b7c639ba883e7ff62fa6b562978a9f255f57942b0f32`.

The instrumented constructor and query checked these physical operands independently of the recorded totals.

- The root read 128 B of directory, 15,616 B of aligned original rank IDs, 279,040 B of headers, and 524,288 B of coefficient pairs. These sum to 819,072 B. Each header contains the checked anchor, identity transform, center, integer mass total, exact unit second moment, and the 3,168 B Fourier seed. All 65,536 published coefficient pairs per head were `(127,0)`.
- The retained exact backing charged 384 B for the exponent bank, 512 B for the directory, 1,002,112 B for exponents and 994,304 B for signed mantissas. The selected-rank bitmap cost 1,024 B. Both publication bitmaps were included in resident space. The raw 64-row suffix added 16,384 K bytes. The other exact partitions had zero reads. This sums to 2,833,792 K, 9,728 B above the direct-BF16 fixture's 2,824,064 K. The added test compared all 7,832 decoded rows to independently generated BF16 words in their original ordering.
- Only the 64 suffix values were acquired, for 16,384 V bytes. The norm record was another 128 B, giving 2,850,304 query bytes in total. The four heads share one group acquisition. The clock seed comes from the original call identity and replica. Dense enumeration verified all selected marks against their original row IDs. The dense shadow is a separate audit.
- Each snapshot uses phase zero and supplies the same rank set to both phase partitions. The native RULER data supply the pinned exponent alphabet. The synthetic Fourier transform and queries are prescribed. Its publication rebuilds and writes the whole growing backing. The table's K publication includes the full cold exact backing, both bitmaps, one root and the 64 raw suffix rows. An unfused cold K input pass adds `256m` bytes. Value publication and the norm write are separate. At the first snapshot, a complete ordinary BF16 K read including the suffix would cost 2,113,536 B, 720,256 B less than the packed query.

## Dense replacement and interpretation

Replaying the native PG-19 64K all-calibration experiment produced the exact archived receipt. At the first scheduled phase, doubling the caps made the original grid reject the sparse word. The reader purchased the remaining partition backing, the second rank, all values, and retained its sunk expenses. The resulting charges were 11,982,208 K, 16,662,784 V, and 128 norm. Its FP32 SHA-256, `2931c2630304664ae656b0bd46f52b8cbd0cb8e5682287c1b3f6a90f9f6a982c`, and the four directed dense residual bounds agree with the direct control. The two natural interior offsets 127 and 255 also took dense replacement, both at the pivot check. The constructed four growth inputs exercised sparse issue. Their same-reader fallback evidence comes from the separate native run.

The four observations establish a finite conditional read pattern, original mark decisions, actual output words, and exact billed operands. The widened construction applies at powers-of-two sealed epochs and allows growing key heights, fields and numerical precision. The additional bits, sparse mark traversal, and the dense action on exceptional tapes belong in its expected query complexity. At fixed BF16 width in fixed dimension, finite logits have a finite range and every omitted relative weight is at least some constant `c > 0`. A sound root then has `B ≥ c(m-r)`, so the gate `B < 1` eventually forces linearly many exact rows or replacement. Seeded finite replays do not estimate a production fallback probability. Each claimed 95% full certificate is per fixed exogenous head and call under the declared independent randomness. A simultaneous four-head or cross-call guarantee, native-distribution sublinear reads, measured device speed, and a general K3 p95 settlement remain open.

## Reproduction

Run from the evidence checkout. Set PACKED to the sibling rank-backing directory, ROOT_PACKET to the sibling aggregate directory, REVIEW to this review directory, and OUT to fresh scratch. Generate the input root and its seed library with the aggregate protocol and point K_ROOT_OUTPUT at the generated 64K development folder. The archived expected outputs are in the rank-backing directory.

```sh
rtk proxy "$PY" -B "$PACKED/packed_growth.py" "$ROOT_PACKET" "$OUT/growth.json"
rtk proxy "$PY" -B "$PACKED/packed_root.py" "$ROOT_PACKET" "$ROOT_PACKET/receipts/matched-seals.json" "$OUT/65536-all-packed.json"
rtk proxy "$PY" -B "$REVIEW/check.py" "$PACKED" "$ROOT_PACKET" "$OUT"
```
