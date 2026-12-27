# Independent check of the one-state header

**Supports the planned sufficient test.** This internal, premeasurement check covers the [plan](../../plans/finite-prices.md), [driver](../../calibration/finite_prices.py) and dependencies at the [pinned revisions](inputs.sha256). It assumes the [finite-state model](../../lattices/finite-shifts.md), including the sign construction and input test, and the [fixed-header bracket argument](../brackets/review.md). The only replays here used synthetic inputs. Population counts, timings, original products and packet performance remain outside this check.

## Uniformity in price

Let \(D_t\) scale the two column blocks by \(\sqrt t,\sqrt{1-t}\). Put \(R=C-CQY\). Factoring the first term and using at most 64 singular values for the remainder gives

$$
\|CD_t\|_*\le \|CQ\|_F\|YD_t\|_F+8\|RD_t\|_F .
$$

Each squared norm involving \(D_t\) on the right is a convex combination of its two squared block norms. Taking the two maxima separately proves the plan's \(U\) at every price, including endpoints. The proposal can depend on both products and on an earlier optimization. It needs no accuracy, orthogonality or optimality guarantee. Fix the header before the random draws. The feasible maps and signs still come from the ridge construction at each requested price.

If \(j>0\) modes exceed \(\sigma\), their sum is at most both \(U\) and \(\sqrt j F\). Thus \(Z=\sum(\tau_i/\sigma-1)_+\le P\) under the proposed test, with \(Z=0\) for no active modes. This is precisely \(puZ/64\le W^2\). For the three planned row counts \(P>64\), so \(\sqrt j/(j+P)\) increases through 64. Ignoring \(U\) recovers \(8F/(64+P)\) in (26). The new test can only reduce the required step. Retain the input condition and require positive task energies for relative brackets. This certifies admission at the chosen step and gives no necessity claim for that step.

## Checks and boundaries

* The [check](check.py) uses the products directly to reconstruct all five squared norms and integer bisection for both upward-rounded roots. The code uses exact integers and fractions, with each root rounded up by less than \(2^{-96}\). The replay needs a true Gram, correct row count, energies and maximum column length. The original [product validation](../../calibration/product_gram.py) establishes the maximum. The bracket binding routine alone trusts that field. The envelope reader expects up to 64 factor columns and dyadic denominator exponents with nonnegative sum.
* Take 32 copies of \(e_1\) and 32 of \(e_2\) in separate tasks. Using these columns as the two factors on the left and their indicator rows on the right gives \(U=8\). Each endpoint has nuclear norm \(\sqrt{32}\). At the midpoint both singular values equal 4. At 128 rows the original, uniform and endpoint-only words are 30972, 30385 and 30259. The last passes both endpoint tests but violates \(8/\sigma-2\le P\). A zero-column trial with the residual included returns the original word.
* With just one nonzero column \(e_1\) per task the exact relative optimum is \(63\sigma^2+2\sigma\) for \(0<\sigma<1\). Both a fresh numerical proposal and an empty trial at price zero enclosed it. The fresh receipt passed numerical and exact replay. This checks a known value independently of the proposal's quality.
* The driver assumes an available original header. Its whole-format equality check recognizes unchanged words in this sweep. The original squared weight threshold exceeds 12 times the activation threshold even at \(c=F\), far beyond a single header increment. Outside these row counts a binding change can preserve the word. At \(m=10\), give each task one nonzero row \((1,39/256,0,\ldots)\) and factor it exactly. Word 30312 changes from weight to activation. The driver would price it twice and the summary would reject the duplicate. Compare words directly if generalizing.

## Cost

For a standalone subspace comparison include the archived continuous proposal work, then the per-map setup and exactly one one-state estimate and exact bracket per map. On unchanged words use the original one-state times. On changed words use the new times. The [summary](../../calibration/format_summary.py) accumulates the new bracket times only on changes. Setup includes checking the proposed factors, computing \(U\) and selecting the header. It starts after loading the archived receipt and excludes obtaining the proposal. Account for shared products, Gram, loading, storage and replay separately. The layer generation timer already includes loading and the nested trial timers for the comparison run. The trial coordinates add no decoder bits.

## Reproduction

Python 3.11.15 and NumPy 2.3.5 produced the [independent checks](check.txt) and [existing synthetic tests](test_finite.txt).

~~~sh
set -e
set -o pipefail
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
dir=artifacts/tc-followup/reviews/subspace-prices
shasum -a 256 -c "$dir/inputs.sha256"
python3.11 -B "$dir/check.py" | diff - "$dir/check.txt"
python3.11 -B artifacts/tc-followup/calibration/test_finite.py | diff - "$dir/test_finite.txt"
cd "$dir"
shasum -a 256 -c SHA256SUMS
~~~
