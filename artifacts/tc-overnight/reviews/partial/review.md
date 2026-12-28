# Independent review of partial product tables

**Verdict.** I support both closedness classifications, the seven-draw limit and the positive lift in [the working note](../../shared/theory/partial/closedness.md). The [input manifest](inputs.sha256) identifies the evidence at base `40977a9`. The supplied [script](../../shared/theory/partial/check.py) reproduced its [saved stdout](../../shared/theory/partial/replay.txt) byte for byte with Python 3.11.15. I checked the proofs separately and wrote [a second check](check.py) using only the Python standard library. This is an AI review in Codex.

## Width two

A marking in a tested component exists precisely when, for some candidate edge in a noncomplete component, neighbors of the two endpoints can reach each other through high vertices after removing both endpoints. A simple path in this search supplies the interior of the cycle. This gives an independent way to test the forest algorithm. Degree at most two limits any remaining path to two attachments. With distinct high trees one may avoid finitely many bad rotations, ensuring linear independence at distance two and a nonzero inner product at distance three. Distance four works even if the ends coincide. For example, a square with a leaf attached to one row has one high vertex. Pick the opposite row independent of it, solve both column systems, and use the leaf column to meet its single prescription. Zero target values pose no problem.

A chord would preserve the marked edge on one shorter cycle. On a chordless cycle of length at least six with all vertices high, a shared exterior neighbor would shorten the cycle since half the length plus two is strictly less than the length. A low first endpoint has no outside neighbor. These facts justify the exterior unit edges in the limiting construction. Those edges force nonzero interior vectors, so alternating perpendicular lines along the odd path contradict the marked product.

**Four-cycle detail.** The proof permits switching to a different shortest cycle in the same component, as does the supplied script. This freedom matters. Take a complete three-by-three graph and append a leaf column at row three. The square on the first two rows and columns has identical neighborhoods on both sides. No orientation of that square alone supplies the required exterior neighbor. Replace row two by row three and use row one as the first endpoint. The leaf now provides exactly the missing unit edge. If no qualifying square has unequal neighborhoods, replacing one vertex at a time forces the entire component to be complete. Explicitly allowing a change of square would make this step easier to read.

## One side of size k + 1

A left null vector with all coordinates nonzero allows each partial column to absorb its constraint in a missing entry. Perturbing a unit null vector and projecting the full columns therefore gives precisely the claimed closure. A triangular witness forces determinant one while its full columns have rank at most k.

I checked the converse for dependencies among full columns and for new columns becoming available during deletion. Restricting the pivot relation after deleting a row makes the retired column redundant on every later subset. Any subsequent substitution uses columns still covering that subset. Initially keeping a spanning family of at most k full columns guarantees a partial pivot among the k + 1 distinct pivots. If deletion stops early, each coordinate functional is nonzero somewhere on the remaining null space. Over the reals their finitely many kernels cannot exhaust it. A single vector thus works for all remaining rows.

## Norm and positivity

The seven draws specify consistent products within each occupied pair. The marked path has task-one weights 1/5, 1/10, 1/10, 1/10 and a final task-two weight 1/5. With exact task two, the endpoint product is one and the final path product vanishes. Quarter-turns convert the absolute endpoint determinant into the reciprocal product of endpoint lengths. The sine addition bound along the path and weighted Cauchy–Schwarz give coefficients 5 and 30 from the reciprocal weights. Writing $u=A^{-2}$ and $s=\sin(\arcsin(u)/3)$, the construction gives $F\le 3s^2u^2/10$. Thus $q=1-2su$ is a conservative lower bound for $1-\sqrt{10F}$ and is positive for large A. The resulting squeeze is

$$
\frac{q^4}{30+5u^2q^2}\ \le\ A^8F(A)\ \le\ \frac{3}{10(3-4s^2)^2}.
$$

Both sides tend to $1/30$. Moving all the angular change to the last edge instead gives first loss zero and second loss $u^2/5$. The distinction between exact and positive budget is essential.

For the lift, $D^{-1}\mathbf 1=\mathbf 1/(h+1)$, so eliminating the new block subtracts precisely $h/(h+1)$ from every old entry and reduces the rank by $h$. This works on arbitrary completions. Strict positivity concerns observed targets. Missing entries may diverge.

## Checks and scope

The [second replay](check.txt) tests every binary three-by-five partial table up to column permutation by enumerating possible null supports and comparing exact ranks. On all 32,768 labelled supports, both criteria agree with existence of a binary obstruction. For four-by-four supports a separate permutation witness search agrees with the width-three criterion. The width-two path search reproduces both saved failure counts. Exact fractions check both budget constructions at four parameter values and sample lifted ranks at base widths one and two. These finite tests complement the general proofs.

Under the [free-word model](../../shared/theory/source-rank.md), closedness on every limiting support suffices for attainment with compact feasible moments and fixed integrable source energies. A failing support only permits an obstruction. The norm example fixes the routing rules and caps each decoded vector separately. The [GF settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open. This contribution covers a factor-reuse issue for free real words. General higher-width supports, optimized routing for this example, and the broader rate and quantization regimes remain outside these results.

## Reproduction from the project root

```sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/partial
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd artifacts/tc-overnight/shared/theory/partial && python3.11 -B check.py | diff -u replay.txt -)
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```
