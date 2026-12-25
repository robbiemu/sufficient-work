# Independent review of the shared vector fit criteria

**Verdict.** I support the local rank threshold, sufficient attainment test, exact fit characterization and width-two closure criterion in [the reviewed note](../../shared/theory/vector-closure.md), subject to the two clarifications below. I checked the version with SHA-256 `9f20e9ba7fa4dab966228d71619c8e480e1336970b097323a8ad375cbc4a05bf` in the worktree based on `40977a9`. The [input hashes](inputs.sha256) identify the evidence. This independent Codex review covers lines 9–89 and 267–349. The five-bit arguments are outside its scope.

## Two readings to avoid

1. At line 291 the sentence about excluding reassignment must refer to the separate eleven-draw instance at its prescribed field sizes. The four-slot table has an exact joint reassignment. Keep the first two rows as displayed, use slots 1 and 2 in row 3, take all row words to be identity matrices and use private words $e_1,e_2,a,a$. Both tasks then get their displayed targets on every draw. The obstruction in the four-slot table requires the displayed assignment.
2. At line 279 use a minor of order $r_i=\dim W_i$ in the restricted matrix. Equivalently, take a maximal minor after expressing the restrictions in a basis of $W_i$. If $r_i<\min(k,|N_i|)$ every minor of that larger order vanishes. The empty minor for $r_i=0$ equals one.

## Rank protection and attainment

Under the [free real book contract](../../shared/theory/source-rank.md), use finite loss ceilings, nonnegative excess allowances, positive weights on the observed slots and $m\ge k$. For each nonzero coefficient vector, the weighted error ellipsoid from one task maps onto the stated closed ball. The coefficient direction $x_j/w_{ij}$ attains the radius. Zero allowance or zero restricted coefficients give the singleton ball. Aligning the two images against $Qx$ shows that relative radius at least one suffices for dependence. The maximum exists for full column rank by normalization. A singular target already has dependence.

For the minimax equality, at an interior minimizer of the top eigenvalue the smallest and largest derivatives on the active unit sphere bracket zero. Compactness gives the one-sided derivative formulas even at a tie. Diagonalizing the derivative restricted to this eigenspace gives a unit vector with derivative zero, also when the eigenspace is one-dimensional. Convexity certifies its scalar minimum at this same parameter. When one matrix vanishes the endpoint infimum gives the formula directly. The reverse triangle inequality gives the singular-value bound. Sharpness applies to rank loss under the two local allowances. Other cells and the common book can prevent the locally extremal perturbation.

On each edge the parent and child coordinate columns have least singular value at least $\rho$. The map between their spans and its inverse each have norm at most $L/\rho$, preserved by the orthogonal extension. On a full edge the original private columns form a basis, so the transported original factors agree throughout the group. This accounts even for slots repeated on nonadjacent rows. The one joining edge carries the entire intersection with earlier groups. Induction therefore handles every repeated slot, including at a rank-deficient singleton group. The product bound along each path yields (2) and compactness gives attainment.

For moving kernels on a finite source, cell means stay bounded, and the explained energy of a disappearing cell vanishes. On the finite positive limiting support the predictions stay bounded too. Replacing the weights and means there by their limits changes the retained error sums by $o(1)$. Strict tests survive a small enlargement of both allowances using fixed interior parameters. Thus the same replacement works on this support along a tail. Dropped errors are nonnegative and the limiting kernel is admissible independently of the replacement books. This gives existence under the stated compactness and support hypotheses.

## Exact and limiting fits

The restricted private row spaces give necessity of (5). For sufficiency, surjectivity makes an order-$r_i$ minor a nonzero polynomial in the parameters of $k$ global rows. Their product is nonzero and has degree at most $\sum_i r_i$. The stated grid works by interpolation, followed by independent local linear solves. Full local rank forces each $W_i$. Lower rank can require enlargement, as the [probe](check.py) illustrates.

For necessity of (6), a perturbation of size at most $1/(n(1+\max_i\|U_{i,n}\|))$ allows all private pairs to be independent by density. The perturbed products still converge. The nearby rank-two projectors $P_{i,n}$ fix the rows of those products, so their limits fix the target rows. For a basis $B_i$ of a limiting plane, $B_iP_{i,n}$ tends to $B_i$ and eventually gives a basis of the nearby plane. Its change of basis from the restricted book is invertible even when the target has rank zero or one.

One common affine chart works after extracting finitely many projective limits. Normalized diameters yield at least two children at every split, with child-to-parent diameter ratios tending to zero. Each pair thus has a nonzero limiting normalized slope difference at its branching vertex. After fixing signs, a vanishing desired minor contributes a log sum tending to negative infinity. In the note's notation, $RPy_n$ is bounded and converges to $Rb$. Therefore $RPy_n-y_n$ belongs to $\ker P$ and satisfies every strict $Q$ inequality eventually. Rational kernel vectors are dense by linear elimination. Clearing denominators scales all orders by a positive integer. Normalizing the root and shifting leaves then adds a common offset to the pair orders. Each plane has a nonzero minor, which fixes its minimum. Exponentiating $Rb$, restoring signs and multiplying child coordinates at each vertex by its positive diameter factor recovers the coefficients independently of the integer orders. This argument permits arbitrary rates of convergence in the original sequence.

Conversely the constructed pair ratios have denominators of minimum order. Every numerator corresponding to a zero minor of $B_i$ has order at least one greater, and every other leading ratio agrees with the corresponding signed ratio for $B_i$. Thus Cramer's rule gives $O(t)$ coordinate error, also when the output map kills one or both directions. For a singleton the first private coordinate suffices. Balancing the common scale and taking $t=(C/A)^{2/\Delta}$ for a sufficiently large fixed $C$ proves the claimed squared error upper bound when $\Delta>0$. At $\Delta=0$ the books stay bounded, giving an exact fit by compactness. Finite tree shapes and minor patterns suffice since the order constraints separate from the real polynomial conditions. Decidability for algebraic data gives no efficiency guarantee.

## Replay and scope

I reproduced the [saved output](../../shared/theory/check_vector_closure.txt) byte for byte with Python 3.11.15. That script checks examples. The arguments above address the universal claims. The independent [exact arithmetic output](check.txt) includes a nonorthogonal threshold and two triples whose absolute minors agree while signed ratios conflict. In the five-slot tree the slopes are $0,t^2,-t,1,-1$. Slots 1 and 2 are forced parallel by the first limiting row and independent by the pair row, preventing an exact fit. With $t=1/n$ the explicit maps give total squared error $33/n^2+4/n^4$ under an entry cap $3n$ at all four sampled values. This checks zero columns, a rank-one target, a singleton and row minima 0, 1 and 2.

Run from the project root in zsh.

```sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/vector-closure
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$theory/check_vector_closure.py" | diff -u "$theory/check_vector_closure.txt" -
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

This is partial progress on the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The fit criteria concern observed predictions at a fixed encoding. Posterior variance still contributes to loss. The local attainment test is sufficient, and the cap exponent is specific to the chosen tree witness. The optimal exponent and the broader finite-rate converse remain open here.
