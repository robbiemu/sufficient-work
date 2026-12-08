# Independent review of the packed hull and growing sampled reader

The 256-row frontier reader beat the matched split-prefix and signed-selective readers at both SmolLM3 PG-19 64K layer-17 group-0 endpoints. It recovered the original adaptive hit sets and returned the same 1,024 FP32 coordinates. On an explicitly constructed growing family, the separate geometric-skip reader obtains the exact shared samples at its stopped level with \(O(\sqrt m)\) expected paid cache bytes under the ideal-bit law. K3 remains open on the pinned decoder cohort. The two endpoints supply no cohort p95, and the native fine-code traffic is still close to a full pass. The growing construction assumes a fixed query family, separated pivot and a known narrow ball of values.

## Native addresses and classification

| Quantity | Cold | Seal |
|---|---:|---:|
| Paid K, including summaries and suffix | 3,441,152 B | 2,755,968 B |
| Matched split K | 3,609,984 B | 3,418,240 B |
| Matched signed-selective K | 4,611,840 B | 4,534,272 B |
| Matched V | 148,224 B | 97,536 B |
| Purchased K rows, including suffix | 3,625 | 1,796 |
| Purchased V rows, including suffix | 579 | 381 |
| Sealed rows with a fine code bought | 62,192 of 65,024 | 55,728 of 65,408 |
| Entire frontier regions with no fine-code purchase | 1 of 254 | 11 of 256 |
| Largest issued per-head RMS ceiling | 4.8771% | 4.8756% |
| Largest realized per-head RMS error | 0.9277% | 0.6934% |

I traced raw operand materialization and the serialized region, rail and row-code buffers while the query ran. Both query ledgers equal the independently counted addresses. The common value-norm read costs an additional 128 B per query. The query creates ancestors from already-bought caps, searches the paid caps for the exact maximum, and materializes clock values only along its traversal. The comparison against the complete random field and all source words happens in the offline verifier. These are distinct logical storage-line purchases with query-local retention. No device timing or cache-miss measurement enters the result. [Address audit](address-audit.json)

The integer audit checked 521,728 frontier row/head scores and 471,680 materialized fine row/head scores against their individual caps. For each stored real score, it increased the BF16 dot to a Python integer at step \(2^{-51}\) and compared its scaled value against the exact dyadic cap with signed squared-integer comparisons. All 298 armed head/level hit and heavy sets match the full field, including the exact earliest maximum at every endpoint. I independently reconstructed the original weighted value RMS and dense attention from these dots and all original values. The native first-entry gate uses the preceding ideal independent row-mark model and per-head 5% risk. The seed replays a single discrete field. [Checks and hashes](address-audit.json)

The independently calibrated RULER-only ladder opens every fine code at both 16K and both 32K endpoints. Its 16K query bills exceed the matched split and signed bills. The two 32K bills clear split by 31,872 B and 33,408 B. All six primary-arm 64K runs, six RULER-only endpoint runs and the separate chronological high/low driver reproduce the frozen receipts byte for byte. The high/low driver's native K bills are 3,573,376 and 2,839,168 B. [Source and receipt pins](pins.json)

## Directed support

Write \(x=k-c\), with \(c\) the stored half-precision center. The integer arithmetic computes \(q=\lambda a+Mu+e\) exactly with \(\lambda\ge0\). Keys and centers use step \(2^{-23}\), the serialized template and matrix use \(2^{-12}\), the query coefficients use \(2^{-16}\), and the remainder uses \(2^{-28}\). The norm cap pays for \(\|u\|_2\) and the remainder cap pays for \(\|e\|_1\max\|x\|_\infty\). The writer rounds \(s=x^\top a\) and \(r=\|x^\top M\|_2\) upward to a \(2^{-8}\) grid. The fixed dot-product budget bounds absolute partial sums before binary64 performs the integral products. Taking the maximum of \(\lambda s+\|u\|_2r\) over the upper-right convex chain therefore encloses every row. The reader adds the directed score of the stored center and applies the outward \(1/\sqrt{128}\) scale to the residual.

Dominated points and lower edges cannot increase a nonnegative linear form. If a chain exceeds seven slots, the componentwise maximum of each consecutive batch dominates every original member. For the pairs \((r,s)=(0,7),(4,1),(2,5)\), the support functional \(r+s\) reaches 7. Separate coordinate maxima give 11. The audit checked 1,000 deterministic point sets at 7,445 exact rational breakpoints, including 182 compressed sets. For every interval between consecutive intersections of the packed lines the packed support is affine and the original support is convex. Checking the two endpoints and terminal slope covers all nonnegative coefficients. Direct integer dot and norm radii on 12,800 archived row/head pairs also covered the sole eight-to-seven compression, in cold 128-row region 350 for head 1. [Reader and hull audit](audit_reader.py)

## Failures found and corrected

With 129 all-zero BF16 K/V rows and 128 sealed rows, the original sparse issuer reached a positive-energy assertion after reading all operands. The final reader detects the zero published norm before sparse work and certifies four exact zero vectors after reading 33,024 B each of K and V, plus the common 128 B. Separate final fixtures cover overflowing query arithmetic, off-lattice publication, zero deterministic known energy, a deterministic anchor straddling \(20\tau\), indeterminate mark-membership and heavy-weight intervals, a fully sealed cache with empty suffix, and a 129-way true pivot tie. The tie search buys every challenger and selects row zero for each head. Grid exhaustion and the checked sparse-unavailable conditions use the charged dense path. [Original zero failure](zero-v2.json) · [Corrected zero case](zero-v4.json) · [Fixture](fallback_bf16.py)

I used a zero fine-basis matrix to force the first paid fine-page solve to fail on the growing-family reader. The writer successfully published the index. The earlier growth adapter then read the basis and widths, returned a dense certified word and left its fine-bank charge at zero. The corrected adapter books 33,408 B before the attempted solve. K rises from 232,576 to 265,984 B, V stays at 98,304 B, and the dense words match. This failure occurred in the high/low adapter. The native primary reader already charged the fine bank before solving. Failed native index publication can retain a partly written index. Only successful append histories have the full publication breakdown in the current receipts. [Before](sunk-before.json) · [Corrected](sunk-corrected.json) · [Reproducer](growth_bank_fallback.py)

## Growing regime and boundary

The constructed keys have eight periodic coordinates, apart from row zero's value 24 in those coordinates. Each fixed native query has coefficients 1 and \(1/8\) on two of them. Its exact dot is 27 at row zero and at most \(9/8\) elsewhere. The fixed seed address zero is charged. With the matching dyadic template, every ordinary region has a \(2^{-8}\)-rounded support far below the incumbent. Only the sink-containing branch needs its descendants. At width \(\Theta(\sqrt m)\) the top sweep reads \(O(\sqrt m)\) records, the additional dyadic search is \(O(\log m)\), and the finest descent touches at most the first 128-row page. No live free-pivot grant enters the query.

Put \(\tau_0=2^{\lfloor(\log_2 m)/2\rfloor}\) on powers of two and \(t=8/\tau_0\). On the scheduled grid through level eight, \(\tau_8t=2\), while every normalized weight is at most one. Thus \(U>t\) excludes that row throughout the horizon. Gaps of the event \(U\le t\) have survival probability \((1-t)^k\). The code bisects their integer locations with outward-rounded integer fixed-point powers and one refined uniform per gap. Independent conditional marks \(U/t\) on the reported addresses and independent upper-interval uniforms on unreported rows reconstruct an iid uniform row field. Each head compares to the same conditional mark. The code compares directed intervals for \(\log(U/t)\) and the exact scaled BF16 dot difference minus \(3\log 2\) at level zero. Almost-sure termination follows from the continuous ideal-bit law. The length-scaled replay stops at that first level on every head. The named seed instantiates a particular finite run. [Boundary tests](gap-audit.json)

At \(b\) fractional bits, multiplying positive unit-interval enclosures outward adds at most two units of roundoff to the sum of their widths. The survival interval for exponent \(k\ge1\) consequently has width at most \(2(k-1)2^{-b}\). The chance of an ambiguous prefix at any tested exponent up to \(m\) is \(O(m^2 2^{-b})\) by a union bound over all possible comparison points. The initial precision is at least \(4\log_2(m+1)\), giving \(O(\log m)\) expected bits per geometric draw and polylogarithmic arithmetic per draw. I checked 3,008 exact powers, all 4,096 equal probability cells for four rows at \(t=1/8\), and shared marks on eight sides of actual weight thresholds using fresh 120-decimal-digit interval evaluations. Some comparisons used 224 random bits. [Independent exact arithmetic](audit_growth.py)

The low-address count \(X\) is binomial with mean and variance \(O(\sqrt m)\). At fixed dimension the pre-fallback storage bill is bounded by \(C(1+\sqrt m+X)\), including all K/V rows of every head. With a budget of order \(m^{3/4}\), for sufficiently large \(m\) a budget fallback requires \(X-\mathbb EX\ge c m^{3/4}\). Chebyshev bounds this probability by \(O(m^{-1})\). Its additional linear dense read therefore costs \(O(1)\) in expectation. The output certificate always has a usable center on this family. Every value is within \(\sqrt{5}/128\) of the unit center. For a verified radius \(R\), the actual FP32 vector \(y\) has normalized error at most \((R+\|y-c\|)/(\|c\|-R)\) for any positive attention weights. The same center itself passes the 5% gate. Exact sample acquisition is the substantive additional task here.

| Sealed rows | Paid K | Paid V | Small-mark addresses | Fine-code rows |
|---:|---:|---:|---:|---:|
| 4,096 | 331,264 B | 18,944 B | 514 | 128 |
| 16,384 | 472,576 B | 19,968 B | 1,015 | 128 |
| 65,536 | 759,808 B | 21,760 B | 2,038 | 128 |

I reproduced the three cold constructions, a single cache appended through all three sizes, and a budget-induced dense fallback. The one-cache run reuses its phase bank, reads 1,048,576 and 4,194,304 B of old keys when enabling deeper levels, and prices each 384-byte serialized value-ball record. The cold construction computes the radius from all values and records its input charge if unfused. The append construction updates the sealed radius from new values and checks the exact 64-row suffix. The storage grows linearly. The abstract rate concerns expected per-query reads under the stated law. The reference implementation has finite address fields and reduction-length limits. In particular, flat dense fallback uses a helper capped at \(2^{25}\) summands. An unbounded mathematical implementation can block its directed sums or use the already-certified center after completing the scan.

The large grid makes the high-mark search empty throughout this family. The native grid, broader query directions, weak value balls, exact ordinary-mass targets and all-call p95 require separate evidence. For example, a 129-way tie forces the charged pivot route to read every challenger. A frozen decoder policy that rarely reaches fine records without this strong pivot and value geometry would supply a materially different growing regime.

## Reproduction

Use the assertion-enabled Python 3.12.10 and NumPy 2.5.5 from the capture environment. Set `REPO` to the research worktree, `FAMILY` to the checked primary source directory, `DRIVERS` to the final growth scripts, `RAW` to the verified raw SmolLM3 directory, and `CONFIG` to the pinned SmolLM3 config. Set `REVIEW` to this directory and `OUT` to fresh scratch. Model and receipt hashes, dependencies, archived statistics and the research worktree revision are pinned in the manifest. [Source manifest](pins.json)

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy "$PYTHON" -B "$FAMILY/paired_hull.py" "$REPO" "$RAW" "$CONFIG" "$OUT/physical64.json" --lengths 65536 --modes base frontier pyramid
rtk proxy "$PYTHON" -B "$FAMILY/paired_hull.py" "$REPO" "$RAW" "$CONFIG" "$OUT/ladder.json" --lengths 16384 32768 65536 --external ruler --modes frontier
rtk proxy "$PYTHON" -B "$FAMILY/check_hull.py" "$REPO" "$CONFIG" "$OUT/boundary.json"
rtk proxy "$PYTHON" -B "$REVIEW/audit_reader.py" "$FAMILY/paired_hull.py" "$REPO" "$CONFIG" "$RAW" "$OUT/physical64.json" "$OUT/address-audit.json"
rtk proxy "$PYTHON" -B "$REVIEW/fallback_bf16.py" "$FAMILY/paired_hull.py" "$REPO" "$CONFIG" "$OUT/zero-v4.json"
rtk proxy "$PYTHON" -B "$DRIVERS/exact_growth.py" "$REPO" "$CONFIG" "$FAMILY" "$OUT/growth.json"
rtk proxy "$PYTHON" -B "$DRIVERS/append_growth.py" "$REPO" "$CONFIG" "$FAMILY" "$OUT/growth.json" "$OUT/append.json"
rtk proxy "$PYTHON" -B "$DRIVERS/hull_hybrid.py" "$REPO" "$RAW" "$CONFIG" "$FAMILY" "$OUT/hybrid.json"
rtk proxy "$PYTHON" -B "$REVIEW/audit_growth.py" "$DRIVERS" "$OUT/gap-audit.json"
rtk proxy "$PYTHON" -B "$REVIEW/growth_bank_fallback.py" "$REPO" "$CONFIG" "$FAMILY" "$DRIVERS" "$OUT/sunk-corrected.json"
~~~
