# Sharp four-query radii on the archived panels

**Supported under the fixed-selection contract.** The span or support rule in [paid_radius.py](../../span/paid_radius.py) achieves every valid closed radius on all 26 panels. Six panels have no valid radius, since even the center admits a bad completion. Six have a positive supremum excluded by a tie. Only 14 have a largest valid radius. The [exact-observation test](../../probes/checked_screen.py) achieves every valid radius on the 25 consistent panels.

| Domain | Contract | Panels | Center | 1/16 | 1/4 | 1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Simplex | Box | 26 | 20 | 12 | 2 | 0 |
| Simplex | Exact | 25 | 19 | 11 | 2 | 0 |
| Simplex | Measured | 26 | 25 | 24 | 12 | 1 |
| Four rays together | Box | 26 | 20 | 14 | 2 | 0 |
| Four rays together | Exact | 25 | 19 | 13 | 2 | 0 |
| Four rays together | Measured | 26 | 25 | 24 | 17 | 9 |

The saved [receipts](../../span/regions) use a common radius for the four rays. The box yields six empty sets of radii, nine positive excluded endpoints and eleven attained maxima there. I also checked each ray separately. [Per-ray intervals and first failing masks](check.txt) show 31 of 104 entire rays guaranteed and 75 entire rays passing on the measured Grams. All 100 individual intervals with consistent exact observations equal their box counterparts. For the simplex, exact observations extend the guarantee only on panel 11, from about 0.430225 to 0.440686.

## Contract and boundary checks

For mixture $q$ in the probability simplex the radius is $1-4\min_i q_i$. Indices are zero-based. Both top-16 lists come from the archived binary64 divisions, interpolated exactly with lower IDs first at equality. The [box](../../plans/paid-radius.md) concerns 64 full squared norms, 256 full dots and ten symmetrized query Gram entries. Each tolerance is $1/1024$ times the geometric mean of the two recorded diagonal values. Require both centered updates to be nonzero with cosine at least $4/5$ for every allowed completion at every included mixture. The order keys supply the masks. There is no further constraint from recomputing orders, anchor means, a head Gram or equality of repeated inputs. The upper examples need at most two dimensions beyond the query span.

The [sector queue](../../span/critical.py) orders lower bounds correctly because radius is affine where one coordinate stays least. Positive combinations of all vertices on a minimizing face meet every strict cut unless one such cut excludes the whole face. A failing open limit leaves other nodes with that same bound to test. An attained failure settles it.

I checked the passing side directly with [a separate traversal](geometry.py) starting from $4q_i\ge 1-r$ for all four coordinates, making all inequalities strict for excluded endpoints. It clips on a comparison where a selected row loses somewhere, retaining equality on the lower ID side. A new vertex arises on an edge with two independent active planes in the three-dimensional simplex. The code counts distinct primitive planes up to sign. Each leaf has every winner weakly above every outsider on all closure vertices. For a priority reversal it checks whether the equality face can satisfy all strict cuts. This covers lower-dimensional ties. Every reported failing segment passed its endpoint comparisons and an interior priority check. Its endpoints share a least coordinate, so the radius varies affinely after normalization. The same comparison test verified all 2,183 ray runs including singleton knots.

[Panel 12](../../span/regions/paid-12.json) illustrates why the endpoint matters. On ray 3 the head cutoff ties IDs 0 and 12 at radius about 0.254230. Just afterward the span test abstains and support still approves. At $9585279972632399/36679529111729015$ ID 8 beats 60 by priority. The box guarantee survives at equality. Immediately afterward the new pair permits a cosine below 0.759. On [panel 8](../../span/regions/paid-08.json) ID 39 wins a full cutoff tie with 43 and the bad pair is attained at the boundary. [Tie replay](samples.txt)

## Separate bounds in both directions

[The checker](check.py) ran the archived predicates on 445 distinct subject and mask pairs. I also proved the passes with [a separate two-scalar check](completion.py). Write $x=Gc,y=Gf$ with candidate columns in $G$ and coefficients $4\mathbf1_S-\mathbf1$ and $4\mathbf1_F-\mathbf1$. For $a=5-4\lambda,b=5-4/\lambda$,

$$
\|ax+by\|^2-9\|x-y\|^2
=(a+b)\big[10\langle x,y\rangle-4(\lambda\|x\|^2+\|y\|^2/\lambda)\big].
$$

For $1/2<\lambda<2$ we have $a+b>0$, so a positive left side suffices by AM–GM. The [saved support test](../../probes/support.md) uses the same identity with rescaled coefficients. Its rounded reciprocal weights satisfy $\sum_i1/\mu_i\le1$ on the switched rows, which suffices for weighted Cauchy–Schwarz. The code prices the combined linear coefficients against outward bounds.

As a cross-check, the [span inequality](../../span/README.md) applies unchanged to the sum coefficients $ac+bf$. Project onto a proposed query combination, subtract the dot error bound from the absolute observed dot and divide the squared positive part by the upper squared length. For the difference, bound the sum of fitted residuals by the triangle inequality and restore the fit cross term and squared norm with outward errors. The check uses 72-bit dyadic fits and outward root bounds. Across all passing simplex regions and individual ray prefixes, $\lambda=1$ sufficed for 383 of 384 distinct box pairs. $\lambda=21/20$ handled the remaining panel 12 pair. All 384 nominal pairs passed at $\lambda=1$. These trials were chosen retrospectively.

For the opposite direction I independently verified the [adverse constructions](../../span/extremal.py). With $e=1/1024$ or 0, take $H'=H+e\,\mathrm{diag}(H)$, $D'=(1-e)D$, $n'=(1+e)n$. I checked all 330 inequalities, positive bordered pivots for $H'$ and nonnegative residual squares $n'_i-(d'_i)^\top (H')^{-1}d'_i$. Orient the two switching groups oppositely on one line. On common rows the largest weighted segment is no longer than the sum of the rest, so every resultant length from zero to their sum is attainable in a plane. I used shift zero except for the [panel 11](../../span/regions/paid-11.json) simplex box witness, where the saved scale uses $-256$. I bounded errors of the two signed residual sums separately and checked strict failure using rational lower squared lengths and an upper cross term. Every first refusal of the union and nominal rules admits failure, including on individual rays. The completion may depend on the offending pair. No claim about all later masks follows.

## Numerical reference and scope

[The numerical replay](reference.py) reconstructed both keys from the original files and summed the 52 components of each new Gram in sequence. Positive Bareiss pivots on distinct rows give Gram ranks 68 on 24 panels, 66 on panel 11 and 4 on panel 14, retaining every coefficient in the update. The maximum normalized discrepancy over the full observations was below $1.514\times10^{-15}$. Panel 14 admits no nominal completion. Candidate 2 must equal query 2 while their dots with query 0 differ by $2^{-40}$.

All 37 successful fixed positive-radius balls matched the saved mask digests and minimum displayed cosines. I verified the other 41 failure witnesses and all sharp measured boundaries, including 5,986 passing subject and mask pairs. Decisions used exact integer products. The measured Grams serve as admissible numerical realizations. Ideal gradients, acquisition timing, performance on new requests and the cutoff and exact-evaluation savings in [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain unchecked. A next test could fix the two scalars before seeing new panels and measure how often an interval remains undecided.

## Reproduction

Internal Codex audit. Use Python 3.11.15 from the repository root with assertions enabled. Only [the five-panel production replay](samples.py) imports NumPy, tested at 2.3.5. It compares every field apart from setup and execution clocks. No new acquisition.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/four-extremal"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/span/extremal.py" | cmp - "$x/span/extremal.txt"
python3.11 -B "$r/samples.py" | cmp - "$r/samples.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
