# Exact boundaries for four-query mixtures

This internal Codex check supports the [sector search](../../span/critical.py) and the [closed-region traversal](../../span/polytope.py) for two fixed integer score tables, ascending ID priority and a predicate depending only on the selected sets. I found two reporting defects in [regions.py](../../span/regions.py) and reproduced both fixes in [regions_checked.py](../../span/regions_checked.py). The [pinned inputs](inputs.sha256) cover the [three-radius plan](../../plans/coverage.md), the [sharp-radius plan](../../plans/critical.md) and just the first two measured Grams.

## Why the boundary is exact

For a probability vector \(q\), the closed ball at \(r\) is \(4q_i\ge1-r\) for all \(i\). Write \(u\) for the uniform vector. In the sector with \(q_j\) least,
\[
q=4q_j u+\sum_{i\ne j}(q_i-q_j)e_i.
\]
This proves the tetrahedral cover and makes \(1-4q_j\) affine there. Replacing vertex \(j\) by \(u\) preserves the abstract facet labels. Overlap at tied minima is harmless.

Each node stores the vertices of a closed polytope and marks the cuts that must be strict. Its normalized sum of primitive vertices gives positive weight to every vertex. Thus a nonempty closure is feasible exactly when no strict plane contains it entirely. The same test on the minimizing face determines attainment. Intersecting the facets common to two vertices gives their smallest face. They form an edge exactly when that face has no third vertex. Cutting therefore keeps the correct vertices even on a line or face. A one-sided equality can survive as a separate branch.

For a leaf, every selected row weakly beats every excluded row on the closure by linearity. Any priority reversal then lies on an equality face containing a vertex. The traversal tests those equalities unless the strict side was already fixed. Every split decides a fresh comparison, so the uncapped tree is finite. The queue visits lower bounds in increasing order. An attained bad minimum settles the search immediately. An open minimum requires checking all remaining nodes at that radius. Every positive step from its limiting point toward its interior witness satisfies all strict constraints. A cap can leave attainment undecided even when a failing segment is known.

## Independent checks

[Exact elimination](regressions.py) imposed all winner–loser inequalities directly and eliminated three mixture coordinates with strict Fourier–Motzkin elimination. Across 16 fixtures, 271 of 383 mask pairs were infeasible and 57 had open minima. Every answer and all 106 closed-ball checks agreed. For example, a first row scoring \(8q_0-5\) beats a zero row first at radius \(1/2\). Reversing ID priority excludes the endpoint. Another fixture caps at node five with a bad open limit at zero. Node six finds an attained failure there. [Regression output](regressions.txt)

The [two-sample replay](check.py) matched the four original receipts after removing only clocks. The corrected region receipts agree too. The check rebuilt both keys from the archived binary64 divisions and verified all 110 ray runs by endpoint and interior inequalities. It summed all 52 numerical Gram components in order, matched the packed integer matrix and evaluated 131 distinct subject and set pairs by direct products. For centered coefficients \(4\mathbf1_S-\mathbf1\), the moments \(X,Y,Z\) pass exactly when \(Z\ge0\) and \(25Z^2\ge16XY\). The omitted common normalization cancels.

The three successful fixed balls and three failure witnesses checked out. At radius \(1/4\) on the first sample the four rays stay above \(0.826\), yet \((34,26,31,34)/125\) has radius \(21/125\) and cosine about \(0.749985\). This is a different point with the same failing masks as the saved witness. For both sharp radii I also requested a full closed-ball split tree without sectors. An independent verifier rebuilt each node by intersecting triples of planes, tested strict-face feasibility and checked every leaf's memberships. All 148 leaves passed. Both approaching segments fail throughout except at their limiting points. [Replay output](check.txt)

## Receipt failures and scope

* On timeout after an inner failure, the frozen code changes status to cap while retaining the failure, triggering line 128. The correction reuses the witness before testing the search clock.
* Take successive disjoint 16-row blocks \(A,B,C\), \(D=2^{51}\), \(v=(1^{48},-3^{16})\) with repeated coordinates and \(u=e_{32}-e_{48}\) using zero-based IDs. For \(DI+(17D/64)vv^\top+uu^\top\), \(A,B\) give \(X=Y=1280D,\ Z=1024D\). Replacing \(B\) by \(C\) increases only \(Y\) by 16. Both cosines display as 0.8. The frozen code retained the passing argument on failure. The correction always saves the exact failure. A witness gives a counterexample only. Its displayed cosine need not minimize the region.

The result concerns stored selections and the paid numerical reference. It leaves the ideal-gradient error, other subjects, acquisition cost and predictive value on new requests unchecked. It supplies neither individual cutoff certificates nor savings in exact evaluations required by [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

## Reproduction

Use Python 3.11.15 with NumPy 2.3.5 from the repository root. The replay writes temporary sample receipts inside this directory.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/regions"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/regressions.py" | cmp - "$r/regressions.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
