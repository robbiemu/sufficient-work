# Independent audit of the two directed FP32 endpoints

I reviewed the guarded proof `f7c9deec63645a58b72f259669ff677e297fd81a31309b61fc6d3e2ff029fcd2`, gate `a55ebdd8dc567d1a340be9722375a44e032b9dfa649977683e255bd4e11c4e4b`, and reader `e19eb22e98d36443f24e72e77e08751867768f64eaa13a9fec0e88a8bd4416c7` against the specified paid readers at base revision `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`. Both the initial and guarded receipts and their separate original-estimator word comparisons reproduced byte for byte. The guarded receipt has SHA-256 `fdc30bfc1620c00e8b201275978bbe019b82469d028705bcd97dd901de2c92f2`. Its word comparison has SHA-256 `6c61d0c51c163130de71335ecd54ad8673999abd3e887efd1f7e4694a3123969`.

| Offset | Four stopping levels | Largest paid error bound as a fraction of original RMS | Independently bounded realized dense error, worst head | K bytes | V bytes | Norm bytes | Fine / rank lines |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 39, 39, 31, 38 | 0.04877093688631847 | 0.009276196 | 3,993,088 | 148,224 | 128 | 2,041 / 2,577 |
| 383 | 32, 36, 32, 43 | 0.0487559457293739 | 0.006933639 | 3,837,440 | 97,536 | 128 | 1,521 / 1,727 |

The middle two numerical columns answer different questions. The paid number follows on the confidence event from the retrieved operands and the FP32 words. The smaller bound uses the complete original tensors after fixing those words and is deterministic on these two tapes. The paid reader and the separate original estimator returned the same 1,024 FP32 words. The distinct cold read counts use the warm serialized index. They exclude preprocessing, scratch traffic and device execution.

## Accuracy and correctness

For fixed original rows and a fixed grid level, all heavy rows enter. The suffix followed by the heavy rows in row order determines the center and its computed upper norm radius. This makes the center, the radius used to normalize the scalar statistics, and the spending anchor deterministic on the original input. The search compares lower and upper enclosures of the heavy mass and threshold before deciding the anchor. The base spend totals 0.005 and the largest bonus spend totals 0.045.

Each first-entry lower weight is valid for the realized row. The variance inversion applies to fixed true coefficients bounded in the observations by the observable statistic, so it permits these sample-dependent lower weights. The Poisson endpoint monotonicity, the two count tails, the energy lower tail, the upper variance tail and the vector Bennett bound give the stated per-level allocation. Increasing the upper increment or variance decreases the Bennett exponent by its integral representation. Intersecting the uniform-in-level events permits an adapted output and stopping decision.

The scalar solver checks its proposed endpoints on the outward side with exact rational products and directed logarithms. Direct interval accumulation of the residual for the emitted FP32 words covers both the algebraic grid and the nominal estimator's reduction. For any proposed nonnegative ratio, its product with the square root of the lower energy times the candidate mass, minus the affine-distance penalty and residual terms, is concave in mass. Applying this to the larger of the two recorded endpoint ratios establishes the smaller-than-5% bound in the table.

The proof grants independent ideal uniform row marks on the complete dyadic partition and a minimum-mark oracle whose adjacent-word interval contains each true minimum. The oracle object's roots must cover the whole pool and its children must be the two actual halves of their parent. The supplied adapter meets that structural requirement. The guarded version uses the lower mark for scheduling, both endpoints in leaf membership, and the lower mark for first-entry lower weights. Correct rounding of every true minimum satisfies this interface. A more permissive oracle could deliver differing words for the same true minimum and trigger the additional parent/child equality check. This can cause abstention. The actual replay's addressed BLAKE2b field supplies a fixed discrete tape. Completing that same field establishes the materialized minima for these two calls. Its distributional coverage remains open.

Under the ideal oracle model, each head on each fixed query has probability at most 0.05 of issuing an invalid vector. The union bound across four heads is at most 0.20, and across the two groups of four at most 0.40, without an independence assumption across heads or queries. The bound concerns the joint event of issuance and error. The program returns all heads together after passing their tests. It aborts at a missing domain or arithmetic condition. All-zero pool norms, zero mark words, and unresolved comparisons can therefore give no result.

The paid path reads the complete three-bit plane and directory, gathers fourth-plane and exact-rank lines by address, and compares the purchased BF16 dots to the verified pivot using integer arithmetic. Its value store decodes the exact suffix and the union of reached value IDs. The full archive arrays are present in the process for constructing the warm index and for posthoc comparison. The query uses a view of the pooled values and indexes it only for requested rows. The certificate does not use a dense original score or a reference stopping decision.

## Independent dense verification

`independent.py` and `weight.c` have no imports from the issuer or its numerical helpers. The audit decoded the original BF16 words on exact integer scales, proved that the signed 64-bit exact dot reductions could not overflow, and compared all dense pivot maxima. It enclosed every original exponential weight with 160-bit directed MPFR operations and independently reconstructed the addressed tape. Comparing weights to directed products of threshold and mark endpoints recovered every heavy and hit hash at the 151 and 147 tests. It checked the heavy mass enclosures and anchors against the MPFR weights.

Quantizing those weight intervals outward on a common 47-bit grid allowed exact integer sums for population mass, numerator, and weighted original energy. I checked that every reported denominator interval covers the true mass, every lower energy lies below the true energy, and every vector radius bounds the realized centered vector deviation. The center check used the identity that this deviation equals the threshold times the sum of observed light values, minus the full numerator, plus the full mass minus the threshold times the light hit count, multiplied by the center. This held at all 298 tests. The final original RMS error compares the integer-enclosed norm of the full, word-specific numerator residual to lower full mass and energy. The resulting dense receipt has SHA-256 `9f4640362c5d02e0e57db54378279acbe1adb42dbd7a21d3e88712ca76c21980`.

I also checked every one of the 161 grid pairs against the exact fourth power. At threshold 1 a light weight and supplied mark word both equal to 1/2 give possible and certain first-entry levels 0 and 1. The adjacent-word interface forces abstention on this ambiguous comparison. In the supplied one-dimensional example the issued FP32 word is exactly 11184811/33554432 and its unnormalized residual has magnitude 1/67108864. The all-zero norm guard and the optimized-Python entry-point guard both fired as specified.

A separately instrumented run checked 894 upper logarithmic budgets, all 1,192 proposed Poisson endpoints with their correct side and outward deviance, and all 298 Bennett-radius lower exponents with independently directed 256-bit MPFR arithmetic. Every check passed and the resulting receipt matched the frozen guarded receipt byte for byte.

## Reproduction

Use the worktree root as the current directory and the assertion-enabled Python from the named environment. The two source files used for the dense check have SHA-256 values `11f8599896e1bf6b45d46cb68efbdc1c3707a6ffdaaf0ca423524fc7d5a557e3` for `weight.c` and `c372d6fc8100122d29a87a9dedc0f55306ce08acd0661f3124839abcd5c3b2a5` for `independent.py`. The proof text's archival revision makes the reviewed oracle topology explicit. Set `ISSUER`, `PROG`, `ARCHIVE`, `OUT`, and `PYTHON` as in the [issuer reproduction](../proof.md#reproduction). For the compiled MPFR checks, the include and library paths below assume an Apple Silicon Homebrew installation.

```sh
rtk proxy mkdir -p "$OUT/mpfr"
rtk proxy cp "$ISSUER/review/independent.py" "$ISSUER/review/check_scalars.py" "$OUT/mpfr/"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$ISSUER/review/weight.c" -lmpfr -lgmp -o "$OUT/mpfr/weights.dylib"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$OUT/mpfr/independent.py" "$ISSUER/receipt.json" "$ARCHIVE" "$OUT/independent-again.json"
rtk proxy cmp "$ISSUER/review/independent.json" "$OUT/independent-again.json"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$ISSUER/review/scalars.c" -lmpfr -lgmp -o "$OUT/mpfr/scalars.dylib"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$OUT/mpfr/check_scalars.py" "$ISSUER/replay.py" "$PROG/progressive_rows.py" "$PROG/row_reader.py" "$ARCHIVE" "$PROG/progressive-rows.json" "$OUT/guarded-scalar-again.json"
rtk proxy cmp "$ISSUER/receipt.json" "$OUT/guarded-scalar-again.json"
```
