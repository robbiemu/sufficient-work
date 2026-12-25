# Independent review of the shear certificates

**Verdict.** I support the rational rank implication and the conditional enclosure of the Frobenius threshold in [the numerical argument](../../shared/theory/shear-bounds.md). A positive rank test proves strict coverage in its specified frame. A successful enclosure proves full row rank for the specified split family and classifies radii outside its uncertainty interval. Neither test estimates the number of individual feasible masks after universal coverage fails.

The [pinned inputs](inputs.sha256) identify the revisions under review on base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. This review covers the [supplementary plan](../../plans/shear.md), the numerical implications of the [threshold theorem](../../shared/theory/shear.md), [rank code](../../shared/shear_rank.py), and [size code](../../shared/shear_bound.py). I inspected the call sequence and witness error handling in the [measurement driver](../../shared/measure_shear.py) and the relevant [synthetic regressions](../../shared/test_shear.py) and [reported output](../../shared/test_shear.txt). I ran the independent replay below. I did not run the driver or the full regression suite, access any model factors, or verify timing, coverage counts or losses.

## Which conclusions follow

For frozen words set $H=U_1-U_0$. Let $(TZ)_i=\langle AZ,H_i\rangle_F$ and let $d_i$ be half the initial squared-distance difference, candidate one minus candidate zero. The signed half-gap favoring candidate one is $TZ-d$. Realizing all strict sign patterns requires surjectivity. A nonzero left null vector would force one constant inner product to take both signs. For full row rank the minimum squared norm at margins $u$ is
$$
(d+u)^\top K^{-1}(d+u),\qquad K=TT^\top
$$
in orthonormal coordinates. Taking signs aligned with $K^{-1}d$ makes the linear term nonnegative and the quadratic increment strictly positive for $u\ne0$. Conversely every pattern works with a sufficiently small margin above $R_*$. This proves the strict comparison used by the code, including failure at equality. With ties favoring recipe zero, equality can cover all masks when every component of $K^{-1}d$ is negative. A strict failure at the boundary alone gives no such conclusion for the tie rule.

**Rank.** Removing duplicates and zeros among the suffix columns preserves the span. A successful pivot minor uniquely lifts the recorded free entries to a rational annihilator. The pivot determinant is a unit modulo the chosen prime and all dyadic denominators are units too. The free rows include a Vandermonde minor because the free coordinate count is below the prime. Grouping the products of left rows with projected differences gives precisely the reported direction-major columns. A nonzero reduced determinant certifies the lifted minor. The bound $8192\cdot65521^2+65521<2^{45}$ covers matrix dots of residues, including the ordinary binary64 Schur updates. Quotient checks, block inverse checks and determinant multiplication agree with the elimination identities. A singular leading block or missed independent column can give unknown even when a different minor works.

**Size.** The floating calculation assumes the input grids and dimension limits, assertions enabled, binary64 arithmetic as specified, ordinary dot kernels and the stated underflow and overflow conditions. BF16 membership is an input precondition. The low-level size function checks magnitude and the decoded weight grid without proving BF16 provenance or the clipping policy. The driver performs the tests before reading the loss table or selected mask.

* For a nonempty frame the orthogonality check gives $\sigma_{\min}(Q)\ge\sqrt{1-\omega}$. Subtracting $\eta$ still gives a positive lower bound for $DJ$. It has as many columns as $D$, so their spans coincide. Perturbing $QQ^\top$ to $(DJ)(DJ)^\top$ costs at most $\eta(4+\eta)$. Comparing the latter with the projector via its nonzero eigenvalues gives the claimed second contribution and the $\omega$ term.
* For a row $h$, forming $hQ$ costs at most $16\gamma\|h\|$ up to underflow, with exact and rounded row norms bounded by $2\|h\|$ and $3\|h\|$. The two substitutions cost at most $80\gamma$ in pair units. The remaining dots, subtraction and product fit within the balance of $128\gamma$. The smallest nonzero joint row unit is $2^{-314}$. A block uses at most 4096 entries. Group Cauchy bounds, two divisions by stored positive scales and the lower-triangle copy give the Frobenius bound using $\delta+256\gamma$. The target uses an exact word midpoint and two sums with at most 5000 and 64 terms. Bounding absolute products gives the stated $16\gamma$ allowance even with cancellation.
* The dot constants dominate the relative factors for 10001 and 129 operations. For norms, even $50\,000\,000$ absolute errors of $2^{-1021}$ contribute less than $2^{-497}$ after a square root. The additive $2^{-400}$ and multiplicative $1+2^{-18}$ cover that effect and the positive scalar rounding chains. The lower eigenvalue test subtracts both Gram uncertainty and the recomputed shifted factorization residual, with extra slack before division by the pad.
* For any finite accepted proposal $x$, set $r=d-Kx$ in the normalized problem. Then $R_*^2=d^\top x+x^\top r+r^\top K^{-1}r$. The last term lies between zero and $\|r\|^2/\lambda$. The residual check includes both data gaps and the rounding of the matrix product. The first dot has a separate allowance including the target gap. The signed lower and upper expressions pad the error terms before possible cancellation. A cap at or below the lower radius excludes universal strict coverage. A cap above the upper radius admits a lift with $\epsilon^2g<(R-U)^2\lambda$. Other caps remain open.

## Exact checks and numerical limits

The [independent replay](check.py) computes rational projections by Gram–Schmidt, explicitly forms the group normals, and checks the residuals against the exact matrices divided by the stored normalizers. Positive rational elimination pivots verify the proposed eigenvalue floor. For each mask in a small case it reconstructs an exact lift, checks annihilation of every original input column, checks its norm, and recomputes the squared distances directly. Seed 41 gives 64 row masks, eight paired masks and four three-row masks. The two-row scale example gives $R_*^2=1154959353/536870912$ and four exact lifts after appending one unused zero coordinate to preserve the split.

For $A=e_1^\top$ and words $e_1^\top,2e_1^\top+e_2^\top$, fixing 64 copies of $e_1$ leaves the shear entry $z=Z_{12}$ free. The signed half-gap is $z-1$. Reversing the words gives $1-z$. In both orders $R_*=1$, yet only the reversed order gives both tie-rule outputs at radius one. Both floating enclosures straddle $R=1$. A second example with 256 orthonormal row normals gives $R_*=8$ for both rows and 64-row groups. The replay also tests zero and dependent normals, dependent distinct input columns, the unscaled diagonal cutoff, prime retries, six directions, and inaccurate proposals.

For $A=2^{60}e_1^\top$ and frozen alternatives $\pm e_2^\top$, $R_*=0$. The bit-one lift moves the second coordinate to about $2^{55}$. Subtracting either unit word rounds to the same binary64 number. The direct diagnostic reports a tie and the new factored diagnostic recovers the positive margin. These are synthetic fixed grid words. This example makes no claim about the recipes produced from that row. Both floating diagnostics remain estimates. The reported norms include padding, even on exact zero.

A second check injected a NaN into the optional witness solve. In revision `216a9b2b` both wrong-sign counts could be zero with nonfinite margins. In the pinned correction `c9c8b65a` the nonfinite, oversized and failed proposals all produce `witness_unknown` and preserve the independent radius result. The measurement driver also records this field separately. A useful follow-up is to recheck any disputed materialized sign by an exact comparison on the stored operands.

## Replay

From the project root, use Python 3.11 with NumPy. This check ran with Python 3.11.15 and NumPy 2.3.5. Its [stdout](check.txt) omits timing. These commands assume the review files are in the directory shown.

```sh
set -o pipefail
d=artifacts/tc-overnight/reviews/shear-numeric
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```
