# Review of the fixed-header Gram certificates

Equations (17)–(19) give valid bounds on the simultaneous relative optimum under the hypotheses of (16). The integer checker evaluates the two expressions exactly for its accepted dyadic inputs. Its one-sided decision rule misses some proven quarter guarantees when the dual test fails. The saved-receipt replay validates the exact certificate and leaves several numerical estimates unchecked. This is an internal automated proof and code review using small local examples. The 1,008 empirical cases and their source Grams require a separate replay. [Certificate statement](../../lattices/brackets.md) · [Measurement plan](../../plans/brackets.md) · [Input revisions](inputs.sha256)

## Why an inadmissible trial can give an upper bound

Fix two nonzero products with 32 columns each, power-of-two width \(r\ge64\), the independently dithered no-wrap fields and a header passing (14). Write \(E_i=\|C_i\|_F^2\), \(s^2=pq\), \(T_t=tC_1C_1^\top+(1-t)C_2C_2^\top\) and \(e(t)=tE_1+(1-t)E_2\). In the relaxed model a shared matrix \(M\) and task inputs \(X_i\) have losses

\[
d_i=rs^2+s^2\|M\|_F^2+\|X_i\|_F^2+\|C_i-MX_i\|_F^2.
\]

For \(M=CQ\) and at most 64 trial columns, zero padding attains the prescribed width in this expression. Consequently \(h(t)\le t d_1+(1-t)d_2\le e(t)\max_i d_i/E_i\) at every price. The width theorem gives the equality of the relaxed and physical supports. [Fixed-width proof](../../lattices/width.md) · [Noise and common-map model](../../lattices/shrink.md)

After minimizing both inputs by ridge regression, the optimal shared weight satisfies \(MM^\top=(\sqrt{T_t}/s-I)_+\), a continuous function of price. Every positive singular mode fits inside the width. Use the same ridge choice for the unpriced task at each endpoint. Comparing neighboring weighted optima gives \(h'=d_1-d_2\), with one-sided derivatives at the endpoints. The derivative of \(h/e\) has the sign of \(d_1/E_1-d_2/E_2\). An interior maximum thus equalizes the ratios. At a maximizing endpoint its priced task has the larger or equal ratio. In each case the signed rotation from (14) supplies an admissible optimum, so \(\max_t h(t)/e(t)\) is the actual minimax value bounded above by (17). The trial coordinates enter only the weighted inequality.

**A missed quarter decision.** Let \(m=72,\ r=64,\ b=4,\ A=I_{72}\). Both batches have a single nonzero column \(32e_1\). The first passing step is \(19/64\), hence \(s=19/16\), and (15) fails. Take \(M=(4e_1,0)\) with all other inner coordinates zero, and give the active columns normalized input coordinates \((7,0)\) and \((7,1)\). The physical weight coefficient \(4\sqrt6\) exceeds \(15/2\). The input coordinates differ on identical original columns, so a common linear map cannot produce them. The residual is \(4e_1\) in both active columns. Equation (17) gives

\[
U=\frac{(64+16)(19/16)^2+16+50}{1024}
=\frac{2861}{16384}<\frac14.
\]

At the middle price the weighted residual has operator norm 4. Every searched \(\eta\le2\) fails because \(2s=19/8\). The verifier returns this valid \(U\), an empty lower bound, and `unknown`. The plan classifies \(U\le1/4\) as `yes` on its own. Checking the upper decision before returning from the failed-dual branch suffices. A six-bit zero-residual variant also violates the physical trial constraints and returns a two-sided certificate. [Verifier](../../calibration/interval.py) · [Exact examples](check.py)

The first passing header selected from the measured row maxima depends on information beyond the Gram. With the four-bit format above, spreading the same column over 64 rows with entries 4 preserves the entire Gram and changes the first passing step to \(19/512\). A Gram and the fixed format suffice for evaluating (17)–(19) once the admission check is established. As a boundary example, at six bits replace the passing header by word zero and retain the standalone verifier's admission flag. The mean of the single active product entry is bounded in magnitude by \(64(63/2)(255/2)2^{-128}<1\), so its normalized bias alone exceeds \(961/1024\). The standalone checker accepts a trial upper below \(1/4\) with that substituted flag. The normal driver recomputes the screen from the row and column statistics. [Exact header screen](../../calibration/exact_screen.py) · [Boundary output](check.txt)

## Dual feasibility and exact arithmetic

With \(W=\operatorname{diag}(tI,(1-t)I)\), \(D=\sqrt W\), \(R=I-QX\) and \(Y=CR/\eta\), the dual condition is \(\|YD\|_{\mathrm{op}}\le s\). Restricting \(R^\top G R\) to the positive support in (18) is exact because multiplying by \(D\) zeroes the other columns of \(Y\). Expanding \(\|(C-MX-Y)D\|_F^2\) and bounding \(2\langle MXD,YD\rangle\) by \(s^2\|M\|_F^2+\|XD\|_F^2\) gives \(rs^2+2\langle CD,YD\rangle-\|YD\|_F^2\) as a lower bound on the weighted loss. Division by \(e(t)>0\) gives (19). The argument only needs the additive noise model. The optimum can have a larger loss under additional center constraints.

The checker forms integer \(R,H,B\) with one common product denominator and restores their dyadic powers in each trace. The small examples independently recompute the bias and column norms using \(C\) directly. They check dual feasibility from the diagonal entries and determinant of the two-by-two output-space matrix \(s^2I-YWY^\top\). All recomputed upper and accepted lower fractions agree exactly. [Direct arithmetic checks](check.py)

For the initial dual matrix, subtracting \((n+1)I\) after two diagonal floors leaves a diagonally dominant positive difference between the rescaled exact matrix and the integer test. Off-diagonal rounding errors have magnitude below one. At a positive pivot \(a\) with column \(v\), the exact Schur complement exceeds its integer lower approximation by \(kI-\{vv^\top/a\}\), where \(k\) is the remaining dimension and braces denote entrywise fractional parts. Each diagonal strictly exceeds the sum of the magnitudes of its off-diagonal entries. Induction through positive pivots proves strict positivity of the original matrix. The check inspected all 1,872 symmetric two-by-two integer matrices with diagonals from \(-4\) to 7 and off-diagonal from \(-6\) to 6. All 282 accepted matrices had positive leading minors.

A residual magnitude \(1-2^{-90}\) at a unit cap has genuine strict slack. The integer test rejects \(\eta=1\) and accepts \(1+2^{-60}\). In a separate row with magnitudes \(2^{30}\) and \(1/2\) in opposite tasks, the strict cap passes when the small component alone is priced. Giving the large component price \(2^{-42}\) violates the cap. The replay checks each orientation. When the trial dual fails, the independent choice \(Y=0\) still gives the lower bound \(rs^2/e(t)\). [Verifier](../../calibration/interval.py) · [Replay output](check.txt)

## Prices and numerical replay

For active columns \((25,0)\) and \((7,24)\), the two signal operators fail to commute. Equal task energies and the symmetry that interchanges the columns make the middle price a maximum by concavity. The two positive singular values there are 20 and 15. Each of the six certificates contains the exact value \(((r-2)s^2+70s)/625\).

For collinear signals of lengths \(1\) and \(1+2^{-60}\), the common ridge loss divided by energy is largest on the smaller task for every shared singular size. The exact maximizing price places all weight on the smaller task. Both energies round to one in binary64, and the proposal chooses zero in both task orders. The exact interval contains the correct value in each order.

There is also a strict interior maximum beyond the last interior point of the price mesh. Take \(r=64,\ b=6\), orthogonal signals of lengths \(a=11023680270216689750613367773280/2^{100}\) and \(256\), and the first passing header giving \(s=495/512\). Set \(u=a/s,\ v=256/s,\ x=\sqrt t\). For \(1-2^{-46}\le x\le1\) only the first mode is active. The relative losses are

\[
 d_1/E_1=(63+xu)/u^2+1/(xu),\qquad
 d_2/E_2=1+(63+xu)/v^2.
\]

Their difference is strictly positive at \(x=1-2^{-46}\) and strictly negative at one, by rational comparison. With \(h\) concave and \(e\) positive affine, every superlevel set of \(h/e\) is an interval. The signs put its maximum inside this price interval, wholly above \(1-2^{-42}\). The proposal chooses one. Bisection in \(x\) using rational signs gives an independent enclosure by the resulting weighted ratio and the larger individual ratio. The verifier's exact interval contains that enclosure. [Constructed signals and sign checks](check.py)

For the archived replay, `case_set` recomputes the six screen cases, compares the trial index, rechecks the saved dyadic trial and compares every exact certificate field. The layer loop compares hashes for its input files and the four named sources. The development check additionally compares the average of the two equal-price numerical losses to the saved expected value at width 64. Editing the stored numerical relative estimate to \(-3\), its price to \(-1\), and its rank to 99 leaves the certificate replay successful. Editing its exact upper fraction fails. Independent validation of the numerical record requires recomputing those estimates. All runs here had Python assertions enabled. Optimized Python removes both the certificate equality assertions and the runner's `assert __debug__` entry check. [Runner](../../calibration/bracket_run.py) · [Replay output](check.txt)

## Gram construction and domain

For \(m\) product rows and limb width \(j\), each signed binary64 dot product has sum of absolute terms at most \(m(2^j-1)^2<2^{53}\). Integer products and all partial sums in a conventional binary64 dot product are exactly representable. Shifting the limb pairs in Python integer arithmetic reconstructs every Gram entry, including signs and transposed cross terms. Direct scalar dot products agree for three small multilimbed or zero Grams. The source regeneration checks the original array dimensions, block totals, maxima, five exact scalar entries and a global floating discrepancy. Replaying intervals from stored Grams relies on those Grams and the original screen statistics. [Gram code](../../calibration/product_gram.py) · [Input revisions](inputs.sha256)

The screen squares (14) using \(s^2=(2m/9)d^2\). For (15) it requires \(r\ge64,\ \min E_i>0,\ k=\min E_i-4rs^2\ge0\) and \(k^2\ge4096s^2\max E_i\). The binary search tests a positive monotone header sequence. The boundary and predecessor checks passed. On multiplying both 32-valued targets by \(2^{112}\), the passing six-bit header step scales by the same factor and the optimum is invariant. The proposal's mesh exponents 161 and \(-64\) exceed its supported range and it raises an assertion. At scale \(2^{200}\) all six headers are unavailable, and the runner raises a missing-`word` error before recording the abstention. These are coverage limits for wider inputs. The measured rates, exact Grams, completeness of the 1,008 decisions and timing are outside this review. [Screen](../../calibration/exact_screen.py) · [Proposal and certificate](../../calibration/interval.py)

## Reproduction

The checks ran locally with Python 3.11.15 and NumPy 2.3.5. The first export below selects the cached wheel used on this machine. The supplied regression output matched its archived copy byte for byte. [New check output](check.txt) · [Regression output](regression.txt)

~~~sh
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
review_dir=artifacts/tc-followup/reviews/interval
shasum -a 256 -c "$review_dir/inputs.sha256"
python3.11 -B "$review_dir/check.py" | diff - "$review_dir/check.txt"
python3.11 -B artifacts/tc-followup/calibration/test_interval.py | diff - "$review_dir/regression.txt"
cmp "$review_dir/regression.txt" artifacts/tc-followup/calibration/test_interval.txt
cd "$review_dir"
shasum -a 256 -c SHA256SUMS
~~~
