# Independent review of layer metrics

**Verdict.** I support the [two-vertex theorem](../../t/theory/layer-metrics.md), the [integer tests](../../t/theory/layer_math.py) under their stated input contract and the [revised report driver](../../t/layer_report.py) on constructed receipts. I reproduced the saved theory test output. The [plan](../../plans/layer-profile.md) asks for diagnostic agreement. This review establishes no empirical rate, primary authorization, runtime saving or guarantee for a new selection made after reweighting.

[Input hashes](inputs.sha256) pin the reviewed revision, including the test dependencies and the observer source. From the repository root run

```sh
python3.11 -B artifacts/tc-overnight/reviews/layers/verify.py artifacts/tc-overnight
```

[Checker](verify.py) and [expected output](transcript.txt) use the standard library. I ran Python 3.11.15 with assertions enabled. Only constructed inputs enter the independent tests. They call `profile` and its helpers directly. They do not call `study`, read panel data or execute the observer.

## Why the tests work

* Positivity of both candidate squared norms and the query squared norm at all allowed vertices is necessary and sufficient for all required cosines to exist. The query factor cancels in comparing two candidates. For a failure at ratio $a/b=t^2$, divide by $b$ and view $(a_k/b_k,(p_k-tq_k)/b_k)$ as planar points. At horizontal coordinate $t^2$, the lowest feasible ordinate lies on a vertex or edge of their convex hull. Rescaling the one or two supporting weights by $1/b_k$ gives a failing mixture. A tie against priority reduces to either another such tie or a strict reversal. The same argument with $c_k/b_k$ and threshold $\tau t$ applies to fixed update vectors.
* Interpolating the ordinate in $t^2$ gives the stated cubic after clearing the positive determinant. Equal ratios need only the endpoint checks. For a genuine cubic, of the derivative roots only $(-C+\sqrt{C^2-3DB})/(3D)$ can have positive second derivative. At that root, substitution gives $9DP=9DA-BC-2(C^2-3DB)t$. The code handles negative $D$ by making the root denominator positive and restoring the sign of $D$ in the value test. It checks the root is positive before squaring it for interval membership. A repeated stationary root cannot hide a strict minimum. For convex quadratics the sign is the sign of $4AC-B^2$.
* The integer endpoint comparison uses the increasing function $x\mapsto x|x|$. Testing against one for strictness relies on integer inputs. The ratio shortcut takes the largest feasible $t$ if $q\ge0$ and the smallest otherwise. This gives a lower bound on each summand $p-tq$. A successful bound is safe. Candidate priority is the original index, including when the proposal puts the larger index first.
* For alignment at a positive threshold, a negative dot fails before squaring. With both endpoint margins nonnegative the binary quadratic can be negative exactly when its cross coefficient is less than $-2\sqrt{f_i f_j}$. The zero-margin limits are included. Maximizing $\tau\sqrt{ab}-c$ on the convex hull gives the common scale by the one-sided derivative toward each vertex. This requires positive norms and fixed vectors. Weighting the metric does not change the selected means or the pool mean in this test.
* For exact orders it suffices to preserve every adjacent comparison. For exact top sets every insider must beat every outsider. Any realized loss of $d$ members requires every entrant to beat every displaced member at the same weights. In the graph search, intersecting neighborhoods can only remove outsiders. The remaining insider count and the decreasing degree order therefore justify both pruning rules. Possible inversions and the largest balanced complete subgraph are upper bounds. With 2,016 pairs, 504 inversions and four losses both pass at equality.

## Independent replay

The independent segment check splits the original mixture coordinate at zeros of either dot and checks the split points directly. On each open interval the signed squared difference is a polynomial of degree at most three in a positive weight ratio. Strip powers of the ratio. Negative end coefficients fail and all nonnegative coefficients pass unless the polynomial vanishes identically under strict priority. With positive ends and a negative middle coefficient, a quadratic or cubic with only real roots must have two positive roots counting multiplicity. All negative roots would force all coefficients positive. A positive discriminant therefore gives a negative interval, a zero discriminant gives a positive double root, and a negative discriminant leaves no positive root. This check uses neither the stationary implementation nor the original Sturm reference.

The [transcript](transcript.txt) covers both priority rules, both cubic signs, perturbations around tangencies and irrational minima, direct interval minimization for alignment and exhaustive three-by-four graphs. A synthetic receipt uses two-dimensional vectors with the input contribution equal to minus half the output. The tied embedding has one quarter of the output moment after including both cross terms. Equal candidate norms within each group make the reference ranks directly sortable by projection. All 27 depth profiles, 26 isolated groups and 26 omissions matched against each of the two fixed orders. The comparison graphs matched independently sorted vertex ranks. Gram-based raw and centered verdicts for two fixed pairs matched direct vector centering over the ordinary, unrestricted and mild families. The checker also exercises undefined norms, a near-threshold asymmetric dot, count boundaries and malformed receipts.

## A failed bound can coexist with agreement everywhere

Take the proposed order to be candidate index order. All candidates have unit norm in each group. Set the query norm to 1,000. Use 13 copies of each of two endpoint groups. Normalize weights to sum to one and let $x$ be the difference between the types' total weights, so $-1\le x\le1$. Give the candidates the following dots in order, using the endpoint values $x=\pm1$ to define each group.

| Candidates | Dot |
| --- | --- |
| 0 through 15 | $500$ |
| 16 through 19 | $700x$ |
| 20 through 23 | $-700x$ |
| 24 through 43 | $-800+(i-24)x$ |
| 44 through 63 | $-900-(i-44)x$ |

These moments are feasible by setting the candidate coordinate along the query to its endpoint dot divided by 1,000 and completing to unit length orthogonally. Each of eight outsiders can outrank every insider, yet at most one four-candidate group does so at a time. The possible inversions total $128+16+190+190=524$. The last two bands reverse on opposite signs of $x$, so the realized maximum is $64+16+190=270$, attained at $x=-1$. The only changes are at $-5/7,0,5/7$, which the checker tests along with their intervening cells. Neither sufficient bound certifies this example, but every mixture achieves at least 12 of 16 and Kendall above one half. A natural follow-up is how often a shared feasible mixture further limits the number of jointly possible reversals.

## Limits of the evidence

The report checks positive norms before calling the ranking test and combines the four tied terms before reweighting. The mild vertices are proportional to $\mathbf 1+26 e_j$. Exact comparisons concern the recorded binary64 components including symmetrized off-diagonal Gram entries. A reported Cauchy violation limits the interpretation to arithmetic on the recorded summaries. The ordinary verdict and the two order comparisons should be reconciled to primary floating results before interpreting coverage. Keep undefined instances in the denominator and report extra controls separately.

The stated pair cost counts constant-degree operations and ignores integer bit lengths. Storing every failing edge can take additional quadratic space, and the graph search can inspect exponentially many insider subsets. The observer copy timer is nested in full scoring and omits some wrapper overhead. Charge full acquisition, direction probes and postprocessing, counting each once. I did not check real receipt coverage, measured timings or the execution of separate control runs.
