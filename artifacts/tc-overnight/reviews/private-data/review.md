# Independent review of the two activation menus

**Supported for the saved costs, conditional on the rank evidence.** The [registered extension](../../plans/private-menus.md) completed all 168 projections. I reproduced [the report](../../reports/private.json) byte for byte and checked every row and all seven family summaries using a separate [standard-library replay](check.py). The SHA-256 of the report is `763cb512df0b6b2027605bd2f6fe6deaf9469257bef59a44f7fbe21907ac7998`. The [884 pinned inputs](inputs.sha256) identify the evidence on checkout base `40977a9`.

The study fixes one projection, two known batches of 32 columns, the original BF16 factors and two frozen W4 words per 64-output tile. Each batch chooses one complete A8 word. Bit 0 means divisor 127 and bit 1 means 128, in batch order. The encoder may pick one unrestricted invertible real inner transform per tuple. Nearest comparisons use Frobenius distance on the prescribed blocks or batches with ties to bit 0. The decoder gets one weight and the two inputs including binary16 scales. With $m$ rows and inner width $d$ this costs $m(4d+16)+64(8d+16)$ logical bits per projection. Scalar nearest rounding after transformation and an encoder for unseen future batches are outside the model.

## Which improvements require separate choices?

The budget bounds the second squared product error. The objective minimizes the first. All counts below are out of 168. The original reference `00` uses the [tiled deterministic staircase](../../plans/shared.md).

| Comparison | Projections |
| --- | ---: |
| Lower second-error feasibility threshold than `00` | 128 |
| Lower unconstrained minimum first error than `00` | 124 |
| Strict gain somewhere, counting infeasibility as infinity | 152 |
| Strict gain somewhere when `00` is feasible | 133 |
| Every optimum mixed somewhere | 56 |
| Every optimum mixed somewhere when `00` is feasible | 35 |
| Every optimum mixed somewhere when both uniform choices are feasible | 21 |
| Lower first error at the original midpoint | 129 |
| Every optimum mixed at that midpoint | 26 |

Thus 19 gains consist solely of extending feasibility. For 21 projections the need for a mixed choice occurs only below the original threshold. The final two rows of the table use the arithmetic midpoint of the original first and last **second** coordinates. The original interval collapses in 89 cases including 14 of the 26 mixed wins. The median relative saving among the 129 positive midpoint gains is 0.2678%, with a range of 0.00719% to 4.70644%.

The midpoint winners are `00` alone in 14, `01` in 7, `10` in 19, `11` in 41, `00` with `01` in 25, and `10` with `11` in 62. The same weight mask wins across each policy tie, and every winning policy has exactly one optimal weight mask at each budget.

**Both endpoint minima are already available to the uniform choices.** For any feasible mixed assignment, keeping the weight and copying its second bit to the first leaves the second error unchanged. Copying the first bit to the second leaves the first error unchanged. This proves the endpoint statement because both uniform assignments are admitted everywhere here. It also explains why the 165 cases with four policies all have a tie somewhere. At a loose enough budget either second bit works with a first-error minimizer. The 56 cases establish a stricter benefit from choosing separately.

[Projection 8](../../shared/private/private-008.json) is a two-tile example. In layer 12 `k_proj` the weight mask is 1 for all four policies. The original midpoint equals the original threshold. In the saved ticks the two choices for batch one cost
$464071411859876673871504379712$ and $459449494564810223837240004416$.
For batch two they cost
$474943987924485328859653107585$ and $476019664508702223014686257025$.
At the lower second cost only `10` wins. At the higher cost `11` joins it. The combined staircase has one step, so testing only its price changes would miss the tie.

## Why the masks are covered

I checked the [count argument](../../shared/theory/activation-counts.md) and its use of [joint interpolation](../../shared/theory/private-words.md), alongside the [earlier count](../activation-counts/review.md) and [rectangle](../rectangle/review.md) reviews. For each active distinct column the difference of squared distances is affine in its transformed image and has nonzero slope. Independence lets one prescribe all these scores. The two count rows sum the scores with multiplicity. Moving all scores slightly downward resolves movable ties toward zero while preserving strict signs. Hence two independent rows admit every pattern, and two equal nonzero rows admit exactly `00` and `11`.

For the weight comparisons, full response rank on shears annihilating the inputs implies full response rank on the larger linear kernel annihilating their span. On interpolating a strict private preimage toward the original columns, a maximal minor of the combined linear system is nonzero at the original endpoint. It remains nonzero somewhere arbitrarily close to the strict preimage. At that point the simultaneous weight equalities matching the chosen word imply strict nearest choices. Interpolation inside the input constraints toward an invertible completion then avoids the finitely many determinant zeros while keeping those choices. The proof gives existence. It does not transfer the shear norm or rank limit to this joint transform.

All 96 banks have internally consistent records. Positions 0, 1 and 2 share one bank with 64 copies of a single active nonzero column. The two counts are 32 and 32. This accounts for the 189 repeated positions across projections. Each other projection reports 64 independent active columns. Every input minor records a nonzero pivot determinant modulo 65521. The 167 successful [tile response minors](../../shared/shear_rank.py) support full rank of the weight comparison map. [Position 87](../../shared/shears/shear-tile-087.json) failed all three suffix activation tests. It uses the [Gram enclosure](../../shared/theory/shear-bounds.md) with eigenvalue floor 0.24999788913358806. I checked the scalar projection, Gram error and shifted eigenvalue inequalities as exact dyadics. This case requires the [stated arithmetic assumptions](../shear-numeric/review.md). Restricting to the 167 weight minors leaves 151 gains, 132 with `00` feasible, all 56 mixed necessities and all 26 mixed midpoint wins.

**Why count rank alone would fail.** Use 32 copies of $e_1$ and 32 of $2e_1$, one class per batch. The first column's two decoded magnitudes are $16383/16384$ and $127/128$ under the actual scale rules. The other column's words double. Every invertible change therefore multiplies the entire second distance comparison by four relative to the first. Mixed choices are impossible despite independent count rows. The distinct-input minor check excludes this example.

## Arithmetic, certificates and accounting

The [driver](../../shared/measure_private.py) reuses the original code identities. Its additional scale proposal divides by a power of two and checks the candidate against adjacent binary16 midpoints. Integer levels are checked against exact dyadic thresholds including endpoint saturation. Decoded scale units times levels fit comfortably in signed 64-bit integers. The [product routines](../../shared/dyadic.py) bound each digit dot and integer code dot below $2^{53}$ before exact integer rescaling and squaring. This assumes ordinary binary64 products and sums or fused operations with no lower-precision kernel. The replay checks the dimension bounds, piece exponents, normalization, 4,752 recorded weight-code checks, source digests and cross-receipt links. It combines 64 original rows per tile with the new costs using the common positive tick and the same weight bit for both losses.

The [solver](../../shared/joint_menu.py) can discard a dominated prefix because every remaining choice can be appended to its dominator. This establishes value coverage. The [report verifier](../../shared/private_report.py) checks omitted alternatives separately, including tied weights that can join at later budgets. I used a different proof check. On these inputs both options always have different costs in each coordinate. A choice strictly worse in both coordinates can never participate in a first-error optimum. The remaining tradeoffs number at most 12 per policy. Split them into halves of at most six and count pairs under simultaneous bounds by sorted insertion and binary search. For each issued interval exactly one mask has first error at most its quoted price and second error at most its upper budget. The saved mask attains the price at the lower endpoint. Integer ticks make the next threshold minus one sufficient, and the maximum possible spend closes the final interval. The sum of per-tile second minima excludes smaller budgets.

This checks 672 curves with 540, 561, 580 and 566 points respectively. The 564 combined steps, 1,362 distinct per-projection marks including midpoints, and 300 tie marks reproduce. A separate count of surviving prefix slack pairs reconciles the 794,557 verifier calls. The two small controls check a missing interior price and a mask joining at constant price. Querying a saved witness alone would leave completeness unverified.

All 168 reservations agree with the pinned driver and limits. Three origins, twice each recorded pre-transition size and the lengths of all four curves give 8,295 charged expansions, at most 1,693 per projection. The largest reported point reservation is 3,696 against one million. Peak process memory is separately recorded as 916,064 KiB. The recorded limits and intervals agree with the supplemental plan. I checked the charges from stage sizes without regenerating solver stages.

| Saved dependency | Seconds | Separate setup seconds |
| --- | ---: | ---: |
| Activation capture including setup | 24.682276 | included |
| Original measurements including row work and output checks | 329.577503 | 1.935251 |
| Tile shear measurements | 75.743796 | 1.981910 |
| Additional two-menu measurements | 64.720192 | 1.967841 |

The original measurements include 45.044613 seconds for costs and 1.814214 seconds for the tile comparison. The additional stage took 66.688033 seconds including setup. Its components include 23.929183 for encoding, 1.206028 for eligibility, 1.226169 for verification, 30.677276 for costs, 7.033695 for assembly and 0.038883 for solving and checking. Joint and shear wall fields precede publication and readback. Offline replay and construction of a joint transform require separate accounting.

I used local receipts and source files only. I did not load a checkpoint, run inference, recalculate raw product losses or determinants, retry an optimization, or independently verify host activity, historical execution order or total worker time. Hashes and source inspection support receipt consistency. The measured inputs and timing remain conditional. The 168 projections reuse the same calibration panels. This is evidence for a restricted [finite-rate problem](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). It leaves [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) open because it still uses full calibration inputs. A follow-up could test whether a smaller retained statistic certifies the same policy ties while charging acquisition and query work.

## Reproduction

Run from the project root with assertions enabled. I used CPython 3.11.15. Both output comparisons should be silent. The independent [transcript](check.txt) includes the restriction to 167 weight minors.

~~~sh
set -eo pipefail
a=artifacts/tc-overnight
r="$a/reviews/private-data"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
python3.11 -B "$a/shared/private_report.py" | cmp - "$a/reports/private.json"
~~~
