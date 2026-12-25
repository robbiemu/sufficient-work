# Independent review of the adaptive distance bound

I checked the dimension argument and its implementation in a separate context in the same author group. I support the conditional lower bound. I assumed that every strictly positive recorded radius forces the indicated strict distance for the same successful transcript. My numerical replay checks the small matrix calculations and the saved scalar certificates. I did not rerun the raw wide traces, construct the wide Gram matrices, or verify the upstream score enclosures.

The reviewed SHA-256 prefixes are `480f04a49565` for the [rank calculation](../../scripts/tc_t2_rank_bound.py), `527967857e08` for the [corrected driver](../../scripts/audit_tc_t2_distances.py), `1bb96f9c2bd7` for its [unit tests](../../scripts/test_tc_t2_rank_bound.py), `84aa5d21f1a4` for the supplied rank proof note and `b1f98e952e8d` for the [plan](adaptive-plan.md). The [independent log](t-distance-review.txt) identifies both pairs of input receipts and the code by full digests.

## From strict distances to products

The projection of each row onto the common span U gives a matrix Y of rank at most dim U. The strict distances imply squared Frobenius error below the sum R of squared radii on any nonempty subset. Transposing both matrices preserves rank and total squared error. After transposition one uses only these two facts. One need not identify the new row space with U. If k is at least dim U and below the smaller matrix dimension p, a rank-k orthogonal projector P can contain the row space of YQ in the chosen orientation.

For the integer proposals Q, the maximum absolute row sum g of QᵀQ is positive and bounds its largest eigenvalue. Thus the strict original inequality survives multiplication by the positive scale and the norm bound, including when Q is singular. Each inexact rounding contributes an absolute error at most half a unit at that stage. The three squared terms and the upward-rounded cross terms in the code bound four times the squared error strictly. The eigensolver needs no accuracy guarantee.

With H = BᵀB, right projection away from P kills YQ. The loss in the trace bound from off-diagonal entries is at most the square root of the product of the squared off-diagonal sum of H and k(p−k)/p. Indeed the squared entries of P sum to k and the diagonal squares sum to at least k²/p. Its diagonal entries lie in [0,1] with sum k, so weighting the diagonal of H by them cannot exceed the sum of its k largest entries. The resulting lower bound contradicts a **strict** upper bound even at equality. The checker tests the gap sign before squaring. Stopping at the first unresolved k is conservative.

For a boundary with nonzero off-diagonal terms let J be the 4-by-4 all-ones matrix, X = 4I − J/2, all radii 1 and Q = 2²⁶I. In original units XᵀX = 16I − 3J. At k = 3 the diagonal tail 13 loses exactly 9 to the off-diagonal term. This leaves 4, exactly R. The code returns 4. Under weak inequalities the hyperplane perpendicular to the all-ones vector works since all four distances are exactly 1.

## Arithmetic and inputs

For accepted binary32 magnitudes the scale exponent lies in [13,26]. The largest left shift is two. A right shift of at least 25 rounds every allowed significand to zero and is exact only for zero. Clamping that shift preserves both the rounding and the inexact count, including subnormals. The second rounding uses floor after a half-unit offset and handles negative values.

Each signed 64-bit dot has absolute product sum at most 1152 × 2⁵². The divisor h is at most 2³⁷. Both the offset numerator and hB have magnitude at most 1152 × 2⁵² + 2³⁶, below 2⁶³. The radius dot is at most 1152 × 4096². Larger scalar sums, squares and budgets use Python integers.

The initial driver `1301567db258` silently truncated fractional radii. For five rows of 3I with radius 1.5 the four-dimensional hyperplane perpendicular to the all-ones vector works since 3/√5 < 1.5. Truncation to 1 gave a spurious lower bound of five. The corrected driver rejects fractional values before conversion. The regression passed. All saved radii were integers in [0,256].

## Receipt replay

The [independent script](t-distance-review.py) checked 37 feasible planes with native proposals, 74 fixed integer proposals against rational rounding and Python integer products, and two skinny matrices with large integer Gram entries. It reconstructed all 36 cap selections from the positive minima and replayed the scalar decisions on 23 distinct subsets using an integer ceiling of the trace loss. The repository tests, driver self-test and [scalar verifier](t-distance-receipts.py) also passed.

| Request | Witnessed pairs | Witnessed rows | First best cap | Rows at cap | Dimension lower bound | Additional products |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Code, zero | 4016 | 1117 | 24 | 817 | 486 | 482 |
| Code, positive | 131 | 96 | 48 | 96 | 86 | 82 |
| Prose, zero | 3698 | 1114 | 32 | 1033 | 541 | 537 |
| Prose, positive | 539 | 379 | 32 | 377 | 327 | 323 |

Four free validation directions can contribute at most four dimensions. Every further complete product contributes at most one. The minima across queries apply because all requested flags share a transcript. Different cutoffs here are separate requests. The lower bounds cannot be added. Arbitrary exact real probes require allowing real alternatives in this argument. For rational alternatives restrict probes to rational directions, as in the [fixed-probe model](../../drafts/tc-fixed-probes.md). This calculation gives no BF16-only result or elapsed-time comparison for [T2](../../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md).

From the repository root with NumPy installed, run

```sh
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.11 -B scripts/test_tc_t2_rank_bound.py -v
python3.11 -B scripts/audit_tc_t2_distances.py --self-test
python3.11 -B artifacts/tc-decision-sprint/t-distance-receipts.py
python3.11 -B artifacts/tc-decision-sprint/t-distance-review.py
```
