# Independent review of the fixed score origin

I replayed the packed baseline and the score-origin reader on SmolLM3 layer 17, KV group 0 from revision `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`. The 22 later-window calls use the frozen schedule, RULER-only fit, exact BF16 operands, addressed replica-zero marks, chronological publications and original weighted value RMS. The six development endpoints and the two mixed-calibration 64K repeats are separate panels.

## Fixed-grid packed queries

| Paid K read statistic | Original packed maximum | Row zero plus suffix | Full raw BF16 | Matched signed | Physical 2+1+1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nearest-rank p95, bytes | 7,069,184 | 7,069,184 | 16,760,576 | 4,692,864 | 3,772,928 |
| Sum over 22 calls, bytes | 117,263,104 | 117,263,104 | 367,660,544 | 100,381,440 | 77,173,120 |
| Calls won by the row-zero reader | 0 | — | 22 | 6 | 3 |

Both packed policies purchase exactly the same persistent K bytes on **each** of the 22 calls. The proposed origin buys one sealed key and the exact suffix. The baseline pivot has already bought all fine codes on 12 calls and at least 99.9% on 15. The new origin buys zero fine rows at setup. Both complete queries reach all fine codes on 18 calls. The new origin costs 279,936 K bytes at p95 including the common eager setup and suffix. The corresponding original pivot stage costs 2,812,928. Subsequent sampling accounts for the equal whole-query bills.

In exact arithmetic, the priority queue for best-first maximum search always contains part of a maximizer's path until it buys a maximizing row. Every node it pops has cap at least the true maximum. After discovery the incumbent gives the same lower bound on what can be popped. Every expanded node and ancestor consequently has a weight cap at least one for any score origin at or below the maximum. The minimum mark is at most one, so the existing tree scheduler must also expand these paths at the first threshold, one, including pricing both child caps. The concrete implementation uses directed score endpoints during tie handling. The measurements establish the whole-query equality on the designated capture.

The exact purchased origin is the earliest global maximum for every one of the 88 later-window heads. The paid output words, complete-tape entry/heavy memberships, adaptive stops, value bytes and norm charges agree. Maximum directed bound at issuance is 4.981833% and the independent dense error enclosure is at most 0.846434% of the original attention-weighted RMS. Maximum-over-head ordinary unopened-mass upper bounds range from 24.2941% to 66.9396%. None certifies 2.5%, while the directed observed maximum is at most 1.65035% over all 22. K publication plus the 22 paid reads totals 131,965,312 bytes. The additional standalone raw input pass costs 16,744,448 bytes. Query-only traffic, writes, resident capacity and CPU/device timing have distinct units. The replay supplies logical transfers and leaves device time unmeasured.

## First-entry proof and boundaries

For a fixed input the chosen origin precedes the marks. It multiplies every dense weight in that head by one positive constant, preserving both the dense output and original weighted RMS. At any fixed threshold, a heavy row has deterministic coefficient equal to its true weight. Only the light rows enter the concentration bounds, with `0 < w/threshold < 1`. The center, energy and budget anchor use the actual weights of the heavy rows and suffix. The stopped FP32 test encloses the residual of the actual issued words and checks both endpoints of the denominator interval. These steps allow any finite heavy weight, including one above one. The probability statement retains the original independent ideal row marks and interval-oracle contract, with 5% per head per fixed call and at most 20% for a four-head group. The finite seeded tapes give direct evidence for the measured calls.

A useful three-row example has two pool weights 1 and 2, one suffix weight 1 and values 0, 1 and 0. At threshold one all rows are heavy or suffix and the answer is 1/2. Dividing all weights by two preserves dense attention but a mark of 3/4 at the first pool row gives a sampled answer of 2/3. Clipping weight 2 to one would give 1/3 with the original origin. The same origin can force a full level-zero scan whenever every pool row is heavy. With shared ideal marks the expected level-zero union size is the sum over rows of `min(1, max over heads of w)`.

A real 129-row BF16 fixture gives row 7 a weight of 2.028114981647472 relative to the purchased origin. It buys all 128 sealed rows at the first threshold in every head. The maximum-origin control buys 67 sample hits, one heavy, at that threshold. The two stopping levels are 11 and 16. A second fixture raises the same query so the signed exponential has no finite upper endpoint. The reader pays its sunk exact K, all 19,456 bytes of another packed full K pass and the index. The deterministic dense word bound passes. [Fixture](nonmax_fixture.py) · [Results](fixture-output.jsonl)

Two of 24 development heads have strictly positive logit gaps, 0.1800732 and 0.2909769. The dense observer reconstructs the actual output words and decisions for these modified distributions. For the held-out panel we also checked the original and proposed exact K row ID hashes. [Dense finite-tape check](direct_check.py) · [Matched receipt check](review_sums.py)

## Length-scaled coarse-origin control

The length-scaled audit buys its external ranked core, exact suffix and published coarse regions before choosing an origin. For head width `d`, let `k = isqrt(d * 2^160)`. Then `k/2^80 <= sqrt(d) < (k+1)/2^80`. A nonnegative binary64 upper score multiplies the upper root and a negative score multiplies the lower root. The rational ceiling in integer units of `2^-266` is therefore an upper bound on each sealed dot. Taking the maximum with all bought dots covers the suffix as well. A downward-rounded conversion with sign-correct inverse-root endpoint supplies the lower bound on the chosen shift used for regional weight caps. A replay check validated these inequalities by exact squaring and compared all 24 chosen origins to the exact full native integer maxima.

At each nonnegative proposal endpoint, scaling a binary64 endpoint by a power of two and taking the ceiling yields the exact integer proposal cap. The fast int64 branch requires a strict bound below `2^62`. Beyond it the calculation uses exact rational ceilings, arbitrary precision cumulative sums and integer address sampling. I checked all 193,271 emitted proposal ceilings. Twenty-five finite values exceeded the previous 4,096 limit, two entries used arbitrary precision, and the largest integer ceiling occupied 64 bits. The earlier guarded control fell back on all six calls. The wide control certified all 24 heads. All six emitted word hashes agree with the original length-scaled maximum-search audit. At 64K both calls have identical K and V bytes. At 16K offset 383 the coarse control costs 15,744 more K bytes and 24,832 more V bytes. The other three shorter calls save 4,608 to 16,128 K bytes. The paid audit refinement still opens 15,104–54,016 fine rows depending on the case. The six-call control uses the standalone raw-K audit and its own fresh random audit. [Instrumented check](coarse_check.py) · [Exact integer observations](coarse-checked.json)

## Reproduction

Use the packed baseline release's reproduction instructions first and preserve the published archive hashes. The baseline `isolated_paid_hull.py`, `paid.json`, `verification.json`, `summary.json` and `witness.json` reproduce byte for byte. SHA-256 prefixes for the four JSON files in this order are `6bb9168b`, `ac1723d6`, `acbb0ca1` and `b036a223`. The score-origin harness used in the final review has SHA-256 `8bfeb537108bf5852bc3dc9663a6d486ac904e2af2fc8df49079f7e0a49f9bf6` and the implementation has `9a05a1e76a3d2bcdd93836150d2f30f0effc326244491ea3fe1c433e260577ca`. The independent fixed-origin outputs match all four files in each of the final later-window, RULER development and mixed-calibration receipts byte for byte. The later-window paid, verification and comparison SHA-256 prefixes are `fba2d3d9`, `a74a132d` and `ff7b6b4f`. The guarded and wide coarse replay hashes are `8e07f817` and `8f8c6c77`. Compiling the signed verifier from fresh scratch with **relative** `-o weights_signed.dylib` reproduces its macOS install-name metadata and hash `d92e0ad7a931e0ebbde189e3aa3edbf3e6be0cf6fe9b1078724f45d24c80c118`.

The commands below run from the experiment worktree and accept relocated packets. Set `BASE` to the baseline packet, `ORIGIN` to the candidate packet, `CHECK` to this review directory, `OUT` to a fresh writable directory, `PY` to the pinned NumPy 2.5.5 Python and `RULER`, `FRESH`, `CFG` to the archive and configuration paths in the baseline instructions. The signed library is in `$OUT/weights_signed.dylib`. `BASE_RUN` is the reviewer's completed baseline execution directory. Each compiled or generated receipt goes to scratch.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
ROOT="$PWD"
REG="$ROOT/artifacts/kv-cache-reuse/rolling-pilots/regional-hull"
rtk proxy "$PY" -B "$ORIGIN/run_origin.py" "$ROOT" "$RULER" "$CFG" "$OUT/weights_signed.dylib" "$BASE/replay.py" "$OUT/fixed-later" --fresh "$FRESH" --old-paid "$BASE_RUN/paid.json"
rtk proxy "$PY" -B "$ORIGIN/run_origin.py" "$ROOT" "$RULER" "$CFG" "$OUT/weights_signed.dylib" "$BASE/replay.py" "$OUT/fixed-ladder"
rtk proxy "$PY" -B "$ORIGIN/run_origin.py" "$ROOT" "$RULER" "$CFG" "$OUT/weights_signed.dylib" "$BASE/replay.py" "$OUT/fixed-mixed" --mixed --lengths 65536
rtk proxy "$PY" -B "$CHECK/direct_check.py" "$OUT/fixed-later" "$RULER" "$FRESH" "$OUT/dense-words.json"
rtk proxy "$PY" -B "$CHECK/review_sums.py" "$BASE_RUN" "$OUT/fixed-later" "$OUT/paired.json"
rtk proxy "$PY" -B "$CHECK/nonmax_fixture.py" "$ROOT" "$BASE/replay.py" "$ORIGIN" "$CFG" "$OUT"
rtk proxy env PYTHONPATH="$REG/scaled-native" "$PY" -B "$CHECK/coarse_check.py" "$ORIGIN/coarse_audit_wide.py" "$OUT/coarse-checked.json" "$ROOT" "$RULER" "$CFG" "$REG/hull" "$REG/growth" "$OUT/coarse-replay.json"
rtk proxy cmp "$OUT/coarse-replay.json" "$ORIGIN/coarse-scale-wide.json"
~~~

The dense finite-tape checker also accepts the baseline, development or mixed-calibration result directories. It derives a complete BLAKE2b row field and reconstructs the final FP32 vector in every lane directly from the dense native operands. The directed error enclosures use the separately compiled MPFR implementation and exact-integer weighted residual calculation in the frozen verifier.
