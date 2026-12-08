# Independent review of the projected row cells

The checked 32-byte row cells and the live directed issuer reproduce both frozen SmolLM3 PG-19 64K layer-17 group-0 outputs at lower query K cost than the split-prefix reader. The first run reads all 65,024 row codes and the second reads all 65,408. Over these two calls, the fused publication and query K total exceeds split by 4,854,656 B.

| Measured on one shared group | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Distinct direct K bytes | 3,303,296 | 2,848,896 |
| Matched split K bytes | 3,609,984 | 3,418,240 |
| Matched signed-selective K bytes | 4,611,840 | 4,534,272 |
| Same reveal addresses on actual signed backing, bytes | 5,653,120 | 4,184,832 |
| Common V bytes | 148,224 | 97,536 |
| Common norm bytes | 128 | 128 |
| Directed levels visited across four heads | 151 | 147 |
| Largest directed bound divided by original value RMS | 0.04877093688631847 | 0.0487559457293739 |

The review used base commit `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` and the authenticated native capture `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. The final reader is `a4949fbfdef4aa83d572d2c2fe0747154161e7b365d5d5eb181642281c103f18`. Its fresh receipt `25a025d1f29d690d64645b93469b6eccd91619eb671771e8a212ca9cafdd90f8` and the original receipt `4c6f6f8107787cbaa9ac9512815a6ba0dca3b62b0ed0352af264e776016df0f1` differ only at the reader source hash.

## Integer checks and physical addresses

I independently decoded the BF16 bit patterns and the sidecar's little-endian bit fields. On every sealed row I checked the signed projection, outward page endpoints, assigned cell, normalized error and the final score inequality with the exact sign and factor of 1/√128. The two endpoints gave 521,728 row/head comparisons. I also checked all 4,076 published page/head allowances against the exact support of the intersection of a cube with a ball. Sorting the nonnegative integer coordinate weights and successively saturating the largest coordinates reduces the remaining comparison to an integer square against the unsaturated sum of squared weights. Every published allowance enclosed this optimum. An independent integer bound on every frozen cell endpoint and midpoint accumulation was below 6.54 trillion.

For a two-coordinate page containing the four axis unit vectors and query (1,−1), the independent reader found the outward FP16 radius 1.0009765625. The page's joint error allowance was 1.4155946303052618 against a signed box allowance of 2. A second page with all rows equal had zero cell-error allowance. I also checked zero-bit coordinates and inclusive upper endpoints.

I traced the actual raw-key and value addresses through the paid walk. Each raw key and value was fetched once, including the suffix. Re-encoding the signed backing and reading only the real directory, compressed sign/exponent and mantissa lines at those same addresses recovered 455,680 and 221,696 original BF16 words. I independently reran both baseline readers and their four append boundaries. The cold sidecar writes 2,375,296 B. Each later seal writes 4,096 code bytes and 640 page-line bytes and rereads one 128-byte page line. The global native rails change at the final two seals. Cumulative extra fused K publication versus split at offset 383 is 5,730,688 B. The two observed query savings sum to 876,032 B.

## Directed issuance and discovery

The wrapper `direct_guard_cells.py` supplies the live packed page and cell caps to the existing chronological issuer. My instrumented execution recorded real raw K/V indices, all gate calls and the emitted words. All fields of its 298 newly computed interval receipts agreed with the archived issuer, including both denominator endpoints, confidence terms, hit and heavy IDs, and pass/fail decisions. I compared all 1,024 actual FP32 words directly. The charged raw K and V address sets agreed exactly with the original replay of the packed cells. The archived independent MPFR verifier also reproduced its dense receipt. Its worst observed errors were bounded by 0.009276196 and 0.006933639 of original value RMS.

The confidence statement uses the reviewed ideal independent uniform row marks and the adjacent-word minimum-mark interface, per head and input. The actual discrete addressed field reproduced these two tapes. Broader distributional coverage remains open. K3 still requires a paid certificate of ordinary attention mass behind the unopened exact keys. The traffic counts unique persistent operand lines with per-call retention. Device latency and panel p95 remain unmeasured.

The outer page lookup in the diagnostic grants current-query maxima and the terminal levels. I computed each tight outward maximum directly from original integer dots. Replacing the looser archived score enclosures with those tight maxima left every reported cost and slack bracket identical. At zero slack the screen opens 1,761 and 749 code blocks and spends 1,832,704 and 996,480 K bytes. An append-maintained producer for those coarse decisions remains open.

The RULER-only ladder also replayed byte for byte. The scheduled-length banks beat split at five of six endpoints, with margins of −396,544 and +13,696 B at 16K, +212,480 and +214,784 B at 32K, and +254,208 and +584,192 B at 64K. The fixed 64K bank wins its two target calls. Every configuration scans all row codes. The five-trace calibration for the primary reader uses PG-19 books 45313 and 55871. The two 64K evaluation calls belong to book 37702. The RULER-only ladder uses its three RULER traces for all learned parameters.

## Repaired range failure

With the identity basis, 128 identical sealed keys equal to 64 times the first coordinate vector, a unit suffix key and query 2³³ times the first coordinate vector, the original reader wrapped the page-cap product 2⁵² × 4096 to zero in int64. The emitted upper score was 5e−324 and the old reader selected the suffix. Every sealed row has true score 2³⁹/√128. The final reader rejects the page-cap budget before forming that product. The producer and reader now bound all relevant fixed-width products and reductions using unbounded Python integers or the checked int16 rail and seven-bit field bounds. The 12 rejection tests covered singular bases, NaN and infinity, subnormal words off lattice, both signed-int64 negative endpoints, invalid bit widths, a projected endpoint outside the signed rails, and access beyond a reader's frozen page count. Rejected appends preserved the prior published streams.

The packed CLI reports a range rejection. The separate dense completion driver catches it on this fixture. It reads all 33,024 B of K and 33,024 B of V, with an additional 34,048 B of setup charged, and emits (0.3125,0,…). If the suffix weight is ε, the exact original first coordinate is (40−ε)/(128+ε) and the original RMS is 1. This agrees with the driver's 4.104078188408708e−13 error ceiling.

On a second, fully in-range input, the nominal reader selects the correct exact pivot but reports a floating shift of zero. Set the first key dot to 256 + 2⁻⁵⁰ − 256 and the suffix dot to 2⁻⁵¹. The rounded reduction drops the middle term. This fixture concerns the nominal estimator. The live directed gate constructs exact shifted native weights for its membership and residual checks.

## Reproduction

Use assertion-enabled Python 3.12.10 with NumPy 2.5.5, the named native config, and the worktree as current directory. Set `REVIEW` to the folder containing the audit scripts, `PACKET` to the checked physical source directory, `RAW` to the verified raw SmolLM3 directories, `DRIVER` to the folder containing the direct-guard, completion and ladder drivers, and `OUT` to an existing fresh output directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export K_BOUND_EXACT="$PWD/artifacts/kv-cache-reuse/rolling-pilots/bound-slack/exact"
export K_SMOLLM3_CONFIG="$CONFIG"
rtk proxy "$PYTHON" -B "$PACKET/physical_rows.py" "$RAW" "$OUT/physical.json" --basis external-ends --bits 256
rtk proxy "$PYTHON" -B "$REVIEW/independent_cells_checked.py" "$PACKET" "$RAW" "$OUT/physical.json" "$OUT/independent.json"
rtk proxy "$PYTHON" -B "$REVIEW/signed_random_audit.py" "$PACKET" "$RAW" "$OUT/physical.json" "$OUT/signed.json"
rtk proxy "$PYTHON" -B "$REVIEW/overflow_witness.py" "$PACKET/.." --expect unsafe
rtk proxy "$PYTHON" -B "$REVIEW/overflow_witness.py" "$PACKET" --expect guard
rtk proxy "$PYTHON" -B "$REVIEW/domain_regression.py" "$PACKET" "$OUT/domain.json"
rtk proxy "$PYTHON" -B "$REVIEW/trace_guarded.py" "$PWD" "$RAW" "$PACKET" "$DRIVER/direct_guard_cells.py" "$OUT"
rtk proxy "$PYTHON" -B "$DRIVER/range_completion.py" "$PWD" "$PACKET" "$OUT/completion.json"
rtk proxy "$PYTHON" -B "$DRIVER/row_ladder.py" "$PWD" "$RAW" "$PACKET" "$OUT/ladder.json"
~~~

| Independently reproduced or generated receipt | SHA-256 |
| --- | --- |
| Checked packed reader audit | `b0e3459c4d48b02944532fe5fcbadc38d25f2a508c5e1aacbeee35abe54fa47a` |
| Signed address decoder | `21f177e6cadce3d2af7e36a42b4110e2c4bd9c666391feca3f11f27afdc98096` |
| Live directed issuer | `2f8bfca3949a4fd884221525c8ee5f6cecd8810c6a36e5f2d0b7fd582ae8ecdb` |
| Gate and actual-address comparison | `847dc490f35825038fbcf177aabbb558afe9dc4bdba26f049dd9326b2e5e12be` |
| Original directed MPFR audit | `9f4640362c5d02e0e57db54378279acbe1adb42dbd7a21d3e88712ca76c21980` |
| RULER-only ladder | `621d2a9a3f6d4c5680782f4d7a61aec4f0aedfae264b4764ae8c7901e4e9b24d` |
| Rejection and nominal cancellation | `d5dec402dddd0d643183efb1f31256e792039b981e777403eec076e01bf4ede0` |
| Dense completion fixture | `d1745ef04444ce836eb4e710dc37a512df242a94b88deb83d4406d6d6528a5dc` |

The signed-address audit reads records selected by the row-cell reader and reconstructs them with the existing signed codec. Its totals are a backing comparison. The independently rerun signed-selective baseline negotiates its own pivot, refine addresses and stopping levels.

