# Independent audit of the two-word shear measurements

**Verdict.** I reproduced the [shear](../../reports/shear.json) and [support](../../reports/support.json) summaries from the archived receipts. They support the proposed counts under the [two-word contract](../../plans/shear.md) and [arithmetic assumptions](../../shared/theory/shear-bounds.md). The [input manifest](inputs.sha256) identifies the revisions on base `40977a9`. The report digests start with `022953a7` and `f9c10c58` respectively.

**Evidence boundary.** The original checkpoint, prompts, activation capture and derived word arrays remain unverified here. I checked links to the recorded hashes, the measurement code and the scalar implications of its receipts. Recomputing the actual Gram matrices, rounded codes, integer dependencies, residue matrices, zero rows, constants and clock readings requires additional evidence or the original inputs. No model execution, new scoring, optimization search or hardware verification was part of this review.

## Strict coverage at the prescribed split

The [earlier argument](../shear/review.md) and [numerical audit](../shear-numeric/review.md) apply to these exact revisions. I verified both sets of input and review hashes. In the full rectangle the split follows coordinate $\lfloor(k-64)/2\rfloor$. For a normalized comparison map $T$ and target $d$, assume $TT^\top$ is positive definite and the cap exceeds the minimum norm at the simultaneous bisectors. For each desired sign vector $\sigma$ one can then lift $d+\epsilon\sigma$ within the cap for small enough $\epsilon>0$. Signs aligned with $(TT^\top)^{-1}d$ exclude universal strict coverage below the threshold. The shear may vary with the mask and the projection.

| Frobenius cap on $Z$ | All strict tile masks | All strict row masks |
| ---: | ---: | ---: |
| 0.25 | 1 | 0 |
| 0.5 | 40 | 38 |
| 1 | 89 | 50 |
| 2 | 133 | 120 |
| 4 | 168 | 168 |
| 8 | 168 | 168 |
| 16 | 168 | 168 |

Each denominator is 168. Every interval excludes the tested radii from its interior and endpoints. Every remaining case at a given cap excludes at least one strict mask. The maximum upper bounds are 2.371046339 at position 117 for tiles and 2.665906850 at 109 for rows, rounded upward. The row lower bound exceeds the tile upper bound at all 168 positions. This agrees with the fact that equal signs throughout a tile give the tile sign.

The [independent check](check.py) uses exact fractions of the stored binary64 numbers to verify the projection and Gram gap implications, eigenvalue margins, residual allowances, quadratic enclosures, radii and signed lift inequality $\epsilon^2 g < (R-U)^2\lambda$. Some starting quantities, including the target error allowance and individual residual norms, can only be taken as recorded. The code's positive eigenvalue and error checks justify the conclusion conditional on those quantities. Materialized midpoint examples cover 4,752 tiles and 304,128 rows. Neither distance implementation recorded a wrong sign or tie. All measured norms fit their chosen caps. The largest recorded activation residual was below $5.02\cdot10^{-14}$. Exact annihilation belongs to the mathematical lift. These observations only check the floating implementations at the requested masks.

## Sparse directions and the changed support

* The original leading-minor tests give **167/168** rank-at-most-one tile successes and **147/168** row successes at the prescribed rank caps 1, 2 or 6. Positions 80, 97 and 109 passed the second prime for rows after a response pivot failed at the first. These tests impose no norm cap.
* Both failed activation tests were at position 87. The [basis supplement](../../plans/deficiency.md) kept support and rank cap fixed. Its [implementation](../../shared/deficiency.py) clears dyadic denominators, reduces integer rows at ordered pivots and checks that every original row reduces to zero. Each newly retained row has a fresh pivot, so these two checks suffice for equality of spans. The recorded ranks of 64 distinct columns are 10 on the last 65 coordinates and 11 on the last 66. The response residues 5928 and 52689 modulo 65521 give **168 tile** and **148 row** successes after this separate supplement.
* All 20 remaining row cases went through [both follow-ups](../../plans/obstruction.md) in order. The [fixed-support check](../../shared/obstruction.py) records **34 blocked rows in 18 projections**, all from zero right word differences. There are no zero left rows or additional recorded dependencies. In the modular screen the activation pivot minor has full retained rank. A nonzero projected residual rules out rational dependence because the pivot minor is invertible after reduction. No nonzero difference survived for exact elimination. Positions **0 and 1** stay open on the original support.
* Replacing the prefix length by $\lceil m/s\rceil$ lengthens the suffix and shortens the prefix. The allowed rectangles need not contain one another. This post hoc test passes in **13/20** cases, including 0 and 1 and eleven of the blocked cases. Positions 39, 47, 53, 54, 88, 89 and 145 remain open on the changed support. The stored leading-block determinants multiply to the reported response residues on every success. No failed pivot is used as a rank upper bound.

For a row let $H=U_1-U_0$. The only movable part of its signed half-gap is $A_L F H_R^\top$. It vanishes identically for $H_R=0$, for $A_L=0$, or for $H_R^\top$ in the column span of $B_R$ since $FB_R=0$. This rules out the opposite bit for **every** shear in the specified rectangle, even with arbitrary rank, directions and magnitude. A negative recorded difference of squared distances forces bit one. Otherwise bit zero wins with the prescribed priority. The replay checks all first blocked indices, signs and excluded masks. The receipts store the exact constant for only the first blocked row per projection.

## Additional check against the loss tables

This is a post hoc observation for separate review. The first forced bit is strictly worse on **both** products in positions **39, 47, 48, 53, 54, 55, 75, 83, 88, 89, 145, 146 and 164**. It disagrees with the archived row midpoint choice in exactly these cases. The changed support passed at 48, 55, 75, 83, 146 and 164 within this set. In the other five blocked projections the first fixed bit is better for both products. That fact alone leaves attainment of an optimum open.

For instance [position 39](../../shared/tables/projection-039.json.gz), row 4413, has constant squared-distance difference $-1781/8388608$. This forces bit one. The two extra integer losses over bit zero are 93555407595940466599207238631424 and 83885274108673831807363863019520 in units of $2^{-106}$. For every attainable mask in any of the 13 cases, switching that row in the free row menu decreases both additive losses strictly. The free menu thus dominates every fixed-support output. Its Pareto points cannot be reached on this support and its first-loss optimum is strictly smaller at any second budget where the restricted menu is feasible. This comparison uses the same fixed activation rule and the same full word and scale payload.

## Two exact controls

Use one-based coordinates in width 130 with 64 weight rows and 64 repeated activation columns. For $A_i=8e_i+e_{65}$ and $B_j=127(e_{65}+e_{130})$ the activation code is exact. The two candidate rows on the active coordinates are $(4095/512,585/512)$ and $(7,1)$, from binary16 scales $585/512$ and 1. The original prefix has length 65. Both candidates vanish to its right, so the constant difference $128407/131072$ forces zero. The second candidate alone gives zero product error. Shorten the prefix to 64 and use the direction $(-1,1,\ldots,1)$ on the remaining coordinates. It annihilates every column and gives the response $(73/64)I$. Taking the left factor equal to the requested bit vector works for all masks. The determinant is 1807 modulo 65521.

Now use $A_i=8e_{i+1}+e_{66}$ and $B_j=127e_{130}$. In the original rectangle the prescribed direction has ones in 66 through 129 and zero at 130. The first 64 response columns miss the last row. Columns 2 through 65 form $-(73/64)I$ and give full rank on the same support. Both examples exercise the distinction between a fixed comparison and an inconclusive pivot. I also checked the synthetic cases against the rank and obstruction routines, rotating the second example's prefix to bring its invertible minor to the front.

## Accounting and reproduction

The [measurement driver](../../shared/measure_shear.py) verifies the setup and log hashes, then reads and reconstructs both words before computing each test. It opens the corresponding loss table afterward and checks both weight encodings for each 128-row block plus the activation encoding. Only the separate materialization uses the requested mask. The original losses were already known when [this supplement](../../plans/shear.md) was planned. The follow-ups use the earlier failures explicitly.

| Pass | Setups | Read | Encode | Check | Test | Read mask | Materialize | Total with setup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tile | 3 | 0.409 | 22.456 | 2.363 | 33.093 | 0.076 | 17.127 | 77.726 |
| Row | 4 | 0.447 | 23.189 | 1.268 | 225.886 | 0.021 | 83.623 | 337.373 |
| Thin | 3 | 0.411 | 22.779 | 1.220 | 140.096 | <0.001 | <0.001 | 166.598 |

Durations are seconds. Each pass records 4,752 weight block comparisons and 168 activation comparisons. Thin has only timer and guard overhead in the mask and materialization fields. Setup totals 6.611 seconds. The reported solve and verification components lie inside the measured test and leave out other work such as proposing the shifted factorization. The row solve and verification together account for 151.509 of 225.886 test seconds. The two supplements add 0.947 and 50.429 seconds including setup, within their respective 120 and 240 second allowances on these clocks. Total recorded time is **633.072 seconds**. External launch, imports, final saves, other jobs, whole-worker budget compliance and stop times require separate accounting. This test leaves earlier input capture, product loss and optimization charges in place. It gives no inference-speed comparison.

I reproduced the [shear report](../../shared/shear_report.py) and [support report](../../shared/support_report.py) byte for byte and matched the [basis](../../shared/test_deficiency.txt) and [obstruction](../../shared/test_obstruction.txt) regression outputs with Python 3.11.15 and NumPy 2.3.5. The independent replay uses only the Python standard library. The pinned reports and log files transitively bind the 504 primary receipts, 168 cost tables and 168 midpoint records. The check rebuilds the two summary structures, recalculates the midpoint budgets and evaluates both selected masks from the additive costs. It reads the stored staircase and row proof candidate without searching for optima.

This is partial evidence for the [project criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) within the [shared W4A8 model](../../plans/shared.md). General codebooks, unrestricted scalar rounding, new calibration inputs and one shared shear across different projections are outside the evidence. The 168 projections share calibration inputs. A useful next question is whether a different minor on the original support resolves positions 0 and 1.

From the project root, compare with the [recorded output](check.txt).

~~~sh
set -o pipefail
d=artifacts/tc-overnight/reviews/shear-data
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
