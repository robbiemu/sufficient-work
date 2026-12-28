# Independent review of the two shared-vector budget laws

**Verdict.** The deterministic budget results hold under the stated exact-$U$ gauge and product-loss encoder. The free-scale support and planar reductions require independent choices from the same dictionary at every column. I found no counterexample to the budget laws in that model. I recommend clarifying the lift of a square witness and the dictionary assumption. Both have small regressions below.

This is a partial contribution to GF, question `8d2dccc7-231e-44d5-8065-3aa7d1186a84`, criterion revision `0585605a-3177-413b-bb21-54c7ccb3eab2`. It explains positive distortion from code geometry and reuse. Separate singular values give the individual floors, and the relative orientation of the two targets can change the optimum. The rate counts index fields with real axes and any free scales supplied without charge. Neither the full finite-rate question nor a general nearest-factor, overload, stochastic or deployment claim follows.

## Evidence and replay

The first four files are in `artifacts/tc-overnight/shared/theory`. The last two are alongside this review. The pins identify the versions checked.

| File | SHA-256 |
| --- | --- |
| `shared_vector_grams.md` | `f3f533a3a07c3c552f9b1547711d37bbee6dedd16170f1a5b6a6f4f83f095b2f` |
| `shared_vector_angles.md` | `7a0ac9f49b27d8e1f264699106c6c4763d8dc9617cd4dbcad74cbe18a6eb3a8d` |
| `replay_shared_vector.py` | `93e8269766bc1850a5759b6a0855faa713c97e8f62b3c77825eb9e2bd5a6f529` |
| `replay_shared_vector.txt` | `d540de5ba659a3d33bf25a3721a4c27416a01b2cf7a34e09742413b725b88b78` |
| [audit.py](audit.py) | `411d7d5259fe9522755691786db4a5b7fd38e708b0b8e6d7b7d8007f86a8cf63` |
| [audit.txt](audit.txt) | `0a4048d36363076a014bc7404cd387dbe1cf42891a8abcc32229b816b5bc7fd2` |

Both comparisons exited successfully with empty diffs under Python 3.11.15. From the theory directory run

```sh
set -o pipefail
python3.11 -B replay_shared_vector.py | diff -u replay_shared_vector.txt -
```

From the directory containing this review run

```sh
set -o pipefail
python3.11 -B audit.py | diff -u audit.txt -
```

The independent script uses the standard library and seed 890732. The integer Gram, discrete interlacing and rational cofactor checks are exact. The continuous checks use floating point with explicit tolerances, including a small symmetric Jacobi eigensolver. They test the formulas and examples. The proof assessment below supplies the continuous argument. I did not run real quantifier elimination, a formal prover or a timing comparison.

## From factors to Grams

Substituting $G=A^{-1}L^\top U$ gives the two claimed factors. At fixed $U,L,R_t$, replacing any proposed private decodes by the prescribed minimizers decreases or preserves both losses because the two private menus are independent given $U$. This preserves feasibility and the minimum for any minimizing tie rule. General nearest-factor rounding need not have this property. The fixed-field counts follow by encoding each list separately, conditional on the decoder information.

Let $D=LC_t$ and $Z=UV_t$. Orthogonal Procrustes maximizes the cross term to $\|D^\top Z\|_*$. Thin singular decompositions strip off partial isometries on both sides, leaving the same nonzero singular values as the product of the square roots of the row Grams. This proves (1), including rectangular, zero and rank-deficient cases. Zero cost is exactly equality of the two row Grams.

**Square witness clarification, Gram note lines 89–92.** The same $L,K_t$ admit rectangular right axes with losses *at most* the square witness losses. Equality of the two optimal Procrustes values suffices for both directions of the bound test. Exact lift of arbitrary slack losses would be false. For $k=2,n=1,L=U=I,C=V=e_1$, the square factors $X=e_1e_1^\top$ and $Y=e_1e_2^\top$ have equal row Grams and loss 2. The rectangular right axes give only 0 and 4. The bound 2 is feasible.

For fixed magnitudes, only distinct decoder Grams matter. Common independent column menus give the histogram count. Integral Gram entries have absolute value at most $nB^2$, giving the state bound, pseudo-polynomial for fixed $k$. For free scales, eliminating dependent rays preserves nonnegativity by subtracting up to the first zero coefficient. Conversely at most $n$ active weights suffice to write the columns and pad with zeros. Common rescaling optimizes $\sqrt S$ at $\sqrt T f$, where $f\le1$ by Frobenius Cauchy–Schwarz after right alignment. Nonzero rays therefore have bounded weights and each support has a compact search. The square polynomial test has bounded degree and $O(k^2)$ variables per support pair. Fixed-dimensional real decision and sampling give the stated rational-input complexity. A facet representation of a lower-dimensional cone must include its span equations.

For the missing-edge example, $K_{12}=0$ equates the quadratic forms of $e_1-e_2$ and $e_1+e_2$. Projecting out the constant vector and normalizing yields the claimed ratio. The two row norms then impose the scalar least-squares lower bound. On the remaining contrast space the proposed weighted graph Laplacian acts by $2a+(k-1)(1-2a)/(k-1)=1$, with the two exceptional eigenvalues $(k\pm1)a$. All weights are nonnegative. This attains $1-\sqrt{1-1/k^2}$ for $k\ge2$ and $n=p-1$, while all $p$ edges attain zero. The script checks every omitted edge in widths 2–7 and perturbed weights.

## Planar construction and boundaries

Expanding the two singular values squared gives the hemisphere identity. Orthogonal conjugation doubles rotations and retains a reflection, covering both components of $O(2)$. The normalized free Gram weights are the fractions of its trace on each ray. They give vertices, all chords, or the hull according to the number of available columns. Inside a full polygon a triangle containing the horizontal target gives zero loss. Outside, an interior maximizer would require the horizontal target itself, so an edge suffices. For an edge, the residual two coordinates have nonnegative last component and can align by Cauchy–Schwarz. This includes diameters, repeated vertices and zero residual. Treat zero traces and an empty set of nonzero rays before normalization.

**Dictionary clarification, Gram note lines 68–75 and 158–166.** Independent columns matter. If the only allowed direction tuples are $(e_1,e_1)$ and $(e_2,e_2)$, each column individually sees both choices but every decode has rank at most one. For $C=U=I_2$ the best free-scale cost is 1. The unrestricted chord gives zero. For constrained menus, retain only permitted supports or fixed Grams.

For fixed positive traces the clipped threshold avoids squaring a negative right side. For a chord, intersect the angular tolerance interval with $[0,\pi]$ before mapping back by cosine. Each projection interval has at most two preimage arcs. Polygon membership uses the actual inward half-spaces, including when the polygon misses the origin. A sorted endpoint sweep retaining closed endpoints and singletons handles those intersections and the task-2 union. On task 1, extrema and any $x=c$ crossings divide each cost into a bounded number of monotone pieces. Two binary searches per piece suffice even for disconnected feasible sets. A simultaneous sweep handles zero-cost polygon membership. Line-circle intersections, cosine addition via square roots and angular ordering by half-plane and orientation justify the stated $O((N_1+N_2)\log(2+N_1+N_2))$ operation count per $U$ after candidate construction, with the separate vertex sorting term. This excludes bit costs and private-axis recovery. More constrained tasks require intersecting their unions.

The script compares 540 chords against a direct two-column Rayleigh quotient after choosing each right-column sign, checks 27 budgets in the triangle example and compares 378 arc queries to a scan of critical points and a grid. It includes a polygon missing the origin. I verified the triangle costs at budgets 0, $1/13$ and $1/4$, including the nearest-ray witness at zero. The third column changes available supports. Rotating the original target instead preserves the index counts. In the metric example the unique closest chord point is the midpoint, fixing the positive scales and an invertible decoder up to column order. Its unique polar target forces the second Euclidean scale to be $255/(73\sqrt{10})$, different from $3/\sqrt{10}$. Projection on each ray varies continuously over compact axes and the minimizing conditions are closed. The resulting compact set, including all ties, makes the gap strict for the specified gauge.

## Principal-angle argument

Each fixed candidate needs at most two distinct eigenvalues per square root of a row Gram, counting zeros. The budget formula (2) applies if both tasks have $N_t=a_td_t+b_tc_t=0$, at most one gap is positive, or every gap is at most $\pi/8$. For a finite menu of covered candidates take the minimum over feasible entries. A scalar root removes that task's dependence on the shared axes. In each nontrivial principal plane, the squared nuclear norm is the squared Frobenius norm plus twice the absolute determinant, giving $M^2\cos^2\theta+N^2\sin^2\theta$. Containment realizes the sorted spectral floor. Surplus directions and forced intersections contribute constants. This verifies (3).

**Interval matching.** Selecting principal vectors preserves the actual mismatch angles. Other selections can only increase them by compression of the cross matrix. For a one-dimensional deletion the projection spectrum on the reduced side includes any trailing zeros. The interlacing cofactor weights give the desired compression. For repeated levels, reserve all but one dimension in each equal-eigenvalue block. Interlacing forces those eigenvalues to persist, leaving the distinct-level construction. The intermediate list $\min(\alpha_{i+1},\gamma_i)$ is sorted, interlaces and still permits the remaining deletions. Padding by $\pi/2$ handles either order. For two windows choose the larger left endpoint, clipped separately to each right endpoint. Both lists stay sorted and realize all distances. The script checks 247 cofactor instances, 2,674 deletion windows and 42,925 paired choices through width 6 on a four-angle grid.

**Attainment.** Forcing $(q_1+q_2-k)_+$ common directions saves exactly the dimensions needed to fit both systems of selected planes. Extra coincidences can borrow unused perpendicular directions. Match surplus axes and rotate each plane by the signed split. Compression then bounds both full losses from above. As a separate example in dimension six let $v(t)=\cos(t)e_1+\sin(t)e_4$, $a=\pi/6$, $b=\pi/3$ and $u=\pi/15$. Use the following spanning lists for the already oriented targets and the decoder.

| Task | Target | Decoder |
| --- | --- | --- |
| 1 | $e_5,v(u),e_2$ | $e_1,e_2$ |
| 2 | $e_5,v(a+u)$ | $v(b),e_5,e_6$ |

Here $h=h'=1$. Intertask lists $(0,a)$ and $(b,\pi/2)$ leave only gap $b-a$. The two nonzero task mismatches are $u$ and $b-a-u$. The script verifies both losses directly with positive lower levels.

**Lower bound.** Along each principal-plane motion the moving frame is horizontal and its velocity singular values are the mismatch speeds. The angle to the fixed subspace is spherical distance to its unit sphere, hence Lipschitz along each transported vector. Min-max preserves that bound. At differentiability times endpoint angles have zero derivative. At an interior multiplicity a common subsequence of stacked singular vectors supplies orthonormal limiting pairs. Testing the perturbed symmetric eigen-equation against the limiting vector gives the derivative without differentiating any eigenvector. The normalized residuals are orthonormal in the moving complement. Taking signs in the singular-value trace bound controls the sum of any selected absolute derivatives by the largest speeds. Integration and the two segments give (4). Sorting the gaps decreasingly checks the strongest subset at each cardinality.

One positive gap needs only the top-angle inequality and monotonicity. For several gaps, partial isometries have strictly convex cosine costs. In the small-gap regime the tangent at $\pi/8$ stays below $\sin^2$ to $\pi/2$ by the derivative pattern and its endpoint value below 1. Composition with the increasing convex outer function supplies global minorants exact on every required split. Their infimal convolution is increasing and convex. The positive-part test in (4), followed by piecewise linear approximation, bounds every weighted excess. The plane construction saturates this bound. The unique split varies continuously and strictly with the positive multiplier for each positive gap in these convex regimes, so the constraint can be met exactly between the endpoints. Endpoints follow by compactness. For partial isometries alignment with the weighted sum of two unit vectors gives the stated radical formula and linear work per trial. Exact termination of numerical bisection is unnecessary.

I checked 190 prefix inequalities, 1,152 weighted bounds, 46 larger single-gap cases and 30 split witnesses, including forced intersections and mixed zero and positive lower levels. For the supplied two-gap alphabet, a repeated column has spectral floor $4-2\sqrt{2}$, which exceeds the worst distinct-column endpoint $222856/284089$. The unequal-rank example pays the additional unit floor. The positive-level swap lowers the zero-budget cost from $20-2\sqrt{73}$ to $12-\sqrt{91}$, verified on explicit square roots. This precludes dropping the small-gap hypothesis wholesale. A remaining question is when a different plane pairing suffices outside the proved regimes.
