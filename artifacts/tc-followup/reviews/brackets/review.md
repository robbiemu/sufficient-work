# Fixed-header brackets and receipt completeness

I checked [the certificate](../../lattices/brackets.md), the [corrected driver](../../calibration/brackets.py) at `2753b23d` and the [strict replay](../../calibration/validated.py) at `b19ba8b0` against the [earlier objections](../interval/review.md). The bounds and one-sided decisions hold under the [width assumptions](../../lattices/width.md). Use the strict replay to establish that every requested receipt was present. [Input hashes](inputs.sha256) · [Local checks](check.py) · [Output](check.txt)

## Admission and optimality

Fix a power-of-two width \(r\ge64\), nonzero products with 32 columns each, the independently dithered no-wrap model, and a header passing (14). The two energies \(E_i\) and maximum column norm follow from the Gram. The maximum row norm needs separate evidence from the products. The driver rechecks the screen and uses the supplied maxima, with the original product checks in [product_gram.py](../../calibration/product_gram.py). Standalone `verify` assumes this admission. Substituting a smaller unverified header can invalidate the upper bound. A failed sufficient quarter test (15) does not preclude a positive decision.

Write \(e(t)=tE_1+(1-t)E_2\). The continuous optimal covariance \((\sqrt{CWC^\top}/s-I)_+\) fits within the width. Ridge inputs on both tasks, including the unpriced task, give continuous losses \(d_i\). Comparing neighboring minimizers yields \(h'=d_1-d_2\) and \((h/e)'=(d_1E_2-d_2E_1)/e^2\), with one-sided endpoint versions. At a maximum the ratios agree or the endpoint's priced ratio dominates. Condition (14) supplies a common admissible rotated solution there. Every relaxed trial thus gives (17) by bounding \(h\) at each price, even when that trial itself violates a field range or the common-map constraint.

For (18) remove only the zero-price coordinates. The operator norm cap on \(Y\sqrt W\) for \(Y=CR/\eta\) bounds the cross term with \(MV\sqrt W\) by \(s^2\|M\|_F^2+\|V\sqrt W\|_F^2\). Expanding the squared residual gives (19). The integer implementation subtracts an extra diagonal unit for the second initial floor. Each Schur update subtracts the remaining dimension on the diagonal. In both operations the difference from the exact matrix is diagonally dominant with positive diagonal. Failure is inconclusive. The universal lower bound \(rs^2/\min E_i\) remains available under the same additive noise law.

## Boundaries and replay

The earlier failed-dual example now returns `yes` with \(361/4096\le D^*\le2861/16384\). Changing the first length from 32 to 8 and using a zero trial gives a failed dual with lower bound \(361/256\), hence `no`. At \(s=1,r=64\), let each task have one nonzero column \(32e_1\). In normalized coordinates use \(M=[10e_1,0,\ldots]\) and input columns \((4,2,2,2,0,\ldots)\). This gives \(U=(64+100+64+28)/1024=1/4\). Increasing an unused input component by \(2^{-90}\) moves the upper bound strictly above the cutoff. Both values round to 0.25 in binary64. The driver distinguishes these and the analogous lower-bound equality, which alone cannot exclude a quarter.

On dividing \(C,s\) by \(2^e\), the trial returns to the original scale as \((2^{-e}Q,2^e X)\). The price and both ratios stay fixed and losses scale by \(2^{2e}\). All six transported trials and certificates agreed exactly at \(e=112\). The \(e=200\) example returned six unavailable headers.

The original driver treats a null saved trial as a request to generate it, even in exact-only mode. The [strict reader](../../calibration/validated.py) rejects a null map or entry before that branch. Synthetic receipts tested that boundary, a stale input hash and a truncated trial. The [schema regression](validated.txt) checked 39 malformed cases. Default replay recomputes the numerical estimates, including discrete prices and ranks, and directly certifies the saved trial. It permits equivalent trial coordinates. Exact-only mode checks the schema and exact conclusions while leaving numerical estimates unverified. Neither mode establishes timing accuracy.

## Independent measured check

For layer 00 `down_proj` only, I checked the clipping receipt binding, Gram totals, maximum column norm, first passing header and predecessor. I expanded the squared bias using \(GQ\) and \(Q^\top GQ\) and matched both exact fractions for all six cases. To check (18) independently I cleared denominators and proposed a square integer matrix \(P\) by rounding an inverse Cholesky factor. The exact congruence \(PAP^\top\) for each cap matrix \(A\) had strictly positive diagonals exceeding the sums of absolute off-diagonal entries. Hence \(P\) is nonsingular and \(A\) is positive definite. A separate SVD of a Gram square root matched both numerical loss pairs and active ranks.

At both widths the 4-bit case exceeds a quarter and the 6- and 8-bit cases meet it. All six exact intervals have width at most \(10^{-5}\). Printed decimals are rounded for comparison. These checks used fresh local proposals. They do not verify original products, worker receipts, aggregate rates or coverage beyond this projection. I inspected [test_brackets.py](../../calibration/test_brackets.py) and its [archived output](../../calibration/test_brackets.txt) without running its two-projection sweep.

## Reproduction

~~~sh
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
dir=artifacts/tc-followup/reviews/brackets
shasum -a 256 -c "$dir/inputs.sha256"
python3.11 -B "$dir/check.py" | diff - "$dir/check.txt"
python3.11 -B artifacts/tc-followup/calibration/test_validated.py | diff - "$dir/validated.txt"
cd "$dir"
shasum -a 256 -c SHA256SUMS
~~~
