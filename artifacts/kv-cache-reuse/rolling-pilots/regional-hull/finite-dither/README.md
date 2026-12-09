# A 48-byte public seed certifies the dithered mass on a fixed query

The first predeclared polynomial seed produced passing sparse FP32 words on both PG-19 64K development endpoints. It saved 105,216 B cold and 260,736 B at seal against the physical split reader. The scanner still decodes all 59,024 packed rows in the fixed complement. Each charged 128 B descriptor contains 48 B of public coefficients. The query regenerates each dither digit from that payload and the row/coordinate address. [Frozen plan and probability statement](protocol.md) · [Original-weight replay](paid.json)

| Quantity | Cold | Final seal |
| --- | ---: | ---: |
| K / V read bytes | 3,038,848 / 614,144 | 3,137,280 / 117,760 |
| Split K / V read bytes | 3,609,984 / 148,224 | 3,418,240 / 97,536 |
| Stops by zero-indexed head | 57, 45, 32, 43 | 33, 41, 33, 47 |
| Ordinary mass upper in pivot units | .049622, .017247, .013732, .021495 | .013185, .030602, .003798, .009634 |
| Missed original sample counts | 624, 21, 3, 24 | 3, 20, 1, 21 |
| Original missed-count ceilings | 1,109, 74, 16, 67 | 16, 68, 8, 62 |
| Actual missed heavy counts | 5, 0, 0, 0 | 0, 0, 0, 0 |
| Heads certified to miss no heavy | 2 | 0 and 2 |
| Maximum original weighted-RMS error | 0.410732% | 0.574526% |
| Regenerated digits | 8,290,304 | 8,323,072 |
| GF(2³²) multiplications | 91,193,344 | 91,553,792 |

All eight original-word and missed-count/HT checks passed. Cold head 0 omitted five original heavies and 624 original sample hits. Its independently enumerable HT loss is at most 0.032089 in pivot units against a 0.056952 ceiling. The maximum missed pool HT fraction ceiling over heads is 3.675% cold and 4.633% at seal. The 384 newest rows and exact tail are paid on the seal query. Turning off the recent rows gives head 0 an ordinary upper of 5.828559 and triggers dense completion at a total cost of 18,256,640 K bytes and 16,760,832 V bytes. Doubling the cold caps also triggers dense completion. A common 128 B V-norm line is charged to both readers on each call. [Fallback replay](recent-boundary.json)

The writer charges 2,687,104 B cold metadata and 6,272 B per 128-row append, the previous 512 B native rail and 128 B row-zero anchor line on append, and a separate common V-norm pass/record. It stores one run-local selected list and one 20 B per omitted-row packed stream for each of the two phases. Cold direct backing is 16,646,144 B and each append adds 32,768 B. The standalone cold writer uses two raw K passes. A cold writer-cache reload of the fixed basis, widths and anchors is 41,088 B. The polynomial adds eleven field multiplications per generated digit, or 180,224 per 128-row append, over the inherited rank, projection, and packing work. The packet measures byte bills and finite outputs; native latency and longer autoregressive reuse remain open.

## The finite law

Take twelve mutually independent uniform field coefficients. Any twelve evaluation addresses determine a bijective Vandermonde map from the coefficient vector to the field outputs. Any smaller address set inherits independence, and projecting each output to its low sixteen bits preserves independence and uniformity. The degree-at-most-eleven polynomial includes draws with zero leading coefficient. Each coordinate's quantization error about its snapped point is a fixed permutation of the centered midpoint grid. This per-coordinate permutation preserves twelve-wise independence when the original keys and layout are fixed.

For the standardized error of any fixed scalar projection, each monomial through degree twelve involves at most twelve distinct coordinates. Odd moments through eleven vanish. Each even moment through twelve is at most that of a unit normal by the multinomial expansion. For one coordinate Jensen bounds the midpoint moment by the continuous centered uniform's moment, and `3^j/(2j+1) ≤ (2j−1)!!`. For zero variance the projection error is zero. Shifted Markov with shift 2/5 and threshold at least 73/20 bounds the lower-tail probability by exactly `89139243855785230336/79766443076872509863361`, below 1/800. The existing radius √(2 log 800) exceeds 73/20.

Apply the bound once to the fixed true Gibbs-weight projection and once to the fixed true largest omitted weight. The original Jensen mass certificate and its directed computation then apply. The union with the retained-word 1/25 and the full-grid missed-HT/count 3/400 risks bounds false issuance by 1/20 **per fixed input, head, and policy**, under the original ideal Li-mark model. The fixed input, mask and paid pivot must be independent of the coefficient draw. The two-phase RULER calibration precedes that draw. A query chosen in response to earlier outputs on the same published seed needs a simultaneous or conditional argument. The specified digest-derived seed is the pointwise replay. Deployment of the finite-law theorem requires a genuine independent uniform draw of the 384 seed bits.

The field check verifies the degree-32 irreducibility criterion, 1,028 field products against bit-polynomial arithmetic, and all 8,372,224 cold-plus-append digits across the ARM polynomial-multiply and portable C implementations. The largest used address is 8,372,223. The current format supports up to 2³² distinct coordinate addresses in one seeded publication. [Arithmetic check](check_field.py) · [Exact bound and digit hash](field.json)

## Reproduction

Use the evidence working tree at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the previously pinned helper packets, the authenticated SmolLM3 raw archives and the assertion-enabled Python 3.12.10 / NumPy 2.5.5 environment. Set `PACKET` to this directory, `OUT` to an empty scratch directory, `RAW` to the authenticated `raw/smollm3` directory and `CHECKED` to the reviewed parent reader packet. Run from the evidence repository root. On Apple Silicon the following commands regenerate the reader and all three receipts.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export K_SMOLLM3_CONFIG=/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json
rtk proxy cp "$PACKET/gf32.py" "$PACKET/check_field.py" "$OUT/"
rtk proxy clang -O3 -march=armv8.1-a+crypto -dynamiclib "$PACKET/field32.c" -o "$OUT/field32.dylib"
rtk proxy clang -O3 -U__ARM_FEATURE_CRYPTO -dynamiclib "$PACKET/field32.c" -o "$OUT/field32-portable.dylib"
rtk proxy "$PYTHON" -B "$PACKET/derive.py" "$CHECKED/dither_mass.py" "$OUT/dither_mass.py"
rtk proxy cmp "$OUT/dither_mass.py" "$PACKET/dither_mass.py"
rtk proxy "$PYTHON" -B "$OUT/check_field.py" "$OUT/field.json"
rtk proxy "$PYTHON" -B "$OUT/dither_mass.py" "$PWD" "$RAW" "$OUT/paid.json"
rtk proxy "$PYTHON" -B "$OUT/dither_mass.py" "$PWD" "$RAW" "$OUT/recent-boundary.json" --recent-runs 0
rtk proxy cmp "$OUT/field.json" "$PACKET/field.json"
rtk proxy cmp "$OUT/paid.json" "$PACKET/paid.json"
rtk proxy cmp "$OUT/recent-boundary.json" "$PACKET/recent-boundary.json"
~~~

The checked parent source has SHA-256 `8953fb4f5dc6fad66ba2ef93c623aaaba16c563ae03350a19fdb2fc1a63d11ca`. The native archive has SHA-256 `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. The fixed control seed and one decimal-free probability upper are in the [field receipt](field.json). All packet text, code and receipt hashes are in [SHA256SUMS](SHA256SUMS).
