# Signed coupling with a fixed ternary grid

This internal Codex check supports the [stacked Gram example and both graph laws](../../coupling/README.md) at the [pinned revisions](inputs.sha256). It covers one joint sender, a single shared rounded weight matrix, expected squared Frobenius errors, identity transforms and unrestricted private randomization. Each ternary scalar costs two bits, including padding. The [transport program](../../../tc-overnight/shared/theory/shared-correlated.md) applies to prescribed input laws since each row has only one random sign. Its optimization over laws also works with these fixed scalar field widths. Packing whole row or block words could change the bit count.

## Source geometry and reuse

The random diagonals use disjoint inner indices. Their product contributes no quadratic term, so fair signs give the exact target mean for every coupling. An edge incurs unit squared loss precisely for a sign disagreement. With only scalar marginals, averaging any assignment with its global negative preserves all losses and proves the convex hull claim.

Swapping the two sign tables preserves both diagonal Gram blocks by addition. The cross block selects the negative entries of the active table, which agree in both instances. Each two-by-two component has one column per task. The row relations in $P$ require the same relative sign of those columns. In $Q$ they require opposite relative signs, forcing one failure per component. One fair root per component realizes either endpoint while preserving independent signs in each input block. Thus the two budget curves are $0$ and $(2-b)_+$ for $b\ge0$.

Append the basic four-cycle with sign rows $(+,+),(+,-)$ to $s$ copies. Dimensions become $m=n=4s+2$ and $k=16s+4$, costing $2(16s+4)(8s+4)$ bits. Cross-block entries stay zero. The component lower bounds add on every draw and the independent roots attain them all at $b=0$. The ratio $1+2s$ rules out a dimension-independent multiplicative estimate from the stacked Gram and common metadata. A free inner orthogonal choice equalizes the feasible orbits by extending the isometry of the listed source vectors.

**Boundary.** Prescribe independent fair weight signs across rows as well. For either 256-bit source, each column gets incompatible requests with probability $1/2$. Following the first row in each component yields independent columns within each task and attains simultaneous minima $(1,1)$. Free dependence between rows matters.

## Graph checks

For a cactus, one flip per negative cycle fixes every cycle parity, including when cycles share an articulation. Tree propagation then works in each component. The replay tests all eight cycle sign patterns and 30 nonempty two-task splits on three squares sharing a row and a column in succession. Sharing edges breaks the count. For rows $(-,+,+),(+,+,+)$ and just column zero in task one, both negative squares are repaired by violating the same edge. At $b=0$ the optimum is one.

Under independent input signs within each task, a same-task relation fails half the time. Pairing consecutive cross edges gives the analogous lower bound of half a failure per pair whenever endpoints are distinct. This uses linearity even when pairs touch. Matching alternate edges gives distinct independent roots on each remaining edge of a simple path or cycle, hence equality. Parallel pairs require zero or one failure according to their signs. Each failed cross relation can charge either task, giving the whole segment above the same-task floors.

Pairwise independence alone can fail. Take three disjoint positive cross relations. Prescribe uniform triples of sign product $+1$ in one task and $-1$ in the other. One mismatch is mandatory. Flipping the first sign couples the triples and choosing all row signs from either task reaches both endpoints. This example also shows why global sign averaging needs care with prescribed laws.

## Replay

Run from the repository root with Python 3.11.15 and the standard library.

```sh
d=artifacts/tc-followup/reviews/signed-coupling
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B artifacts/tc-followup/coupling/check.py | diff -u artifacts/tc-followup/coupling/check.txt -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```

Both transcripts matched. The [independent check](check.py) computes integer products on all draws of the paired sources and one direct sum. For uniform input laws it enumerates whole row words, duplicates the smaller support to equal size and solves the assignment by subset recursion. Splitting a word uniformly among its duplicates lifts any coupling to uniform marginals. An optimum is a permutation by cycle elimination. Dropping row fairness gives lower bounds, exact by simultaneous sign averaging for symmetric laws. The parity case has separate witnesses. Prices $(1,0),(0,1),(1,1)$ certify the individual and sum floors. Prices $(2,1),(1,2)$ certify both endpoints by attaining the sum floor plus the respective individual floor.

This is partial evidence for the [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General optimized transforms, clipping, overload, vector codes and nested lattices remain outside this check. The original script prints floating trigonometric values for the relaxation. Its optimality and external sources are outside this review.
