# Independent review of least rank for a linear family

**Verdict.** The [argument](../../shared/theory/linear-rank.md) at SHA-256 `f5d898cc8b9b6797da89440136a8a3cee14154af6d6e29f555e72393305ed87b` is sound under the [two-word contract](../../shared/theory/shear.md). The [implementation](../../shared/linear_rank.py) at `a3113b5a3405258a7c8fc85fa37c9268c258784ff69607e50fefbd871a84d54d` agrees with my rational examples and the [post hoc plan](../../plans/linear-rank.md). I checked the self-contained dimension proof independently of the cited paper. The [input hashes](inputs.sha256) also pin the earlier stages used to select cases.

This addresses part of the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The same decoded weight serves both products, with the ordinary activation words and all scales charged. The encoder knows both input batches. It chooses a linear space for one projection before the mask and can use a different member for each mask. A successful rank test transfers every attainable cost pair of the free menu because $G^{-1}=I-Z$ fixes both inputs and the decoder just receives the selected words. Refitting those words, requiring a norm cap or choosing a common transform across projections would change this conclusion's hypotheses. The wider criterion remains open.

## Why the lower bound holds

The two fixed words per group give a squared-distance difference $2(d_i-\langle AZ,H_i\rangle_F)$ with $H_i=U_{i1}-U_{i0}$. The score $\langle AZ,H_i\rangle_F-d_i$ is affine in $Z$ and must be positive for word 1. A nonzero annihilator $w$ of the linear part makes the weighted sum of the scores constant. Choosing 1 on its positive support and 0 on its negative support makes that sum nonnegative. Reversing the choices makes it nonpositive. At least one inequality is strict since a 1 requires strict positivity. This handles one-sided $w$, identical words and ties at 0. Full row rank is necessary.

I checked the argument for the dimension of $\mathcal S$ without assuming products of distinct changes vanish. In the basis for a maximum-rank $X$ the relation $XY+YX=0$ forces the displayed triangular blocks. The indicated minor has one forced factor of $t$ from its middle row. Its linear term uses the identity corner and one entry of $J$, forcing $J=0$. This step is vacuous for $k=2r$. The following counts persist even when the displayed blocks depend linearly on each other.

* The $D$ blocks square to zero and anticommute in pairs. In any product longer than $\dim \mathcal D$, expansion in a basis and swaps force a repeated factor. A longest surviving product therefore has image in the common kernel. Induction on the quotient produces simultaneous strict upper triangular form, valid also for a zero space.
* The trace of the top-right equation gives $\operatorname{tr}(FH)=0$. On the real linear space of pairs, $F=H^\top$ forces both to vanish. This proves the bound $rh$ for the pair image.
* For an element in the kernel of the projection onto $(D,F,H)$, its remaining block $C$ commutes with every possible $D$ by anticommutation. Containment in this centralizer suffices. Pairing $C$ by trace against $LD-DL$ gives zero. Distinct diagonal entries of $L$ make this last map injective on strictly upper triangular blocks. The kernel contributes at most $r^2-\dim\mathcal D$.

Adding the $D$ image gives $r(k-r)$. The zero space can issue only one mask for $g\ge1$. Every image lies in its kernel and every kernel contains $\operatorname{col}B$, yielding the other two bounds. Consequently the maximum rank in any successful space must pass all of (1).

## Attaining the bound and testing its scope

With $V^\top B=V^\top P=0$, all $Z=PMV^\top$ are allowed. The derivative of the score in the coordinate $M_{ab}$ is exactly $(P^\top A^\top H_iV)_{ab}$. Full row rank permits arbitrary strict margins by a linear solve. Disjoint rectangle witnesses embed by padding their right vectors with zeros and using the left coordinate subspace in $\ker V^\top$. Generic sufficiency fixes $B$ and the frame. Since each group has its own nonempty set of output rows, one can choose a different row per group and prescribe its two projections independently using the full column ranks of $P$ and $V$. This realizes a coordinate minor of determinant one. The resulting polynomial claim requires freely variable weights and differences. Actual clipped differences depend on the weights.

For a tight example take $k=4$, $B=[e_1\ e_2]$, $P=B$ and $V=[e_3\ e_4]$. Use rows $e_1,e_2,e_1,e_2$ for $A$ and $e_3,e_3,e_4,e_4$ for the differences, with first words equal to the original rows. The four comparisons read the four entries of $M$ against $1/2$. Filling the entries with the requested bits realizes every mask strictly. Rank one permits at most three independent scores. Replacing any difference by $e_1$ freezes that comparison for all admissible $Z$ despite unchanged dimensions.

In width two with $B=0$ the note's nonlinear witness equals $(a,b)^\top(1,-a/b)$ for $b\ne0$. The factors pair to zero and the first column gives both scores when the midpoints equal $A=I$. All four strict signs occur at rank one. Taking all those witnesses in one linear space would violate the dimension test. Thus the distinction between a cap on an entire linear space and a cap on individually selected changes is necessary.

## Arithmetic and implementation

The dense test removes only zero and repeated activation columns before choosing pivots. A nonzero modular pivot determinant certifies independence over the rationals. Any further dependence among the retained columns prevents this certificate. The resulting linear equations uniquely fix the pivot entries of the right frame for the chosen free rows. The first $s$ free rows have determinant $\prod_{j=1}^s j\prod_{i<j}(j-i)$, a unit at all three primes for the supported widths. Solving the transposed pivot system sets the remaining part of the left frame. The code computes $AP$ implicitly and multiplies its columns by the respective entries of $HV$, left index fastest. The restricted branch keeps precisely the original prefix for the left factor.

The [arithmetic routines](../../shared/shear_rank.py) require exact conversion of the finite inputs, enabled assertions and ordinary binary64 integer-exact accumulation in range. BF16 values lift exactly under gradual underflow. Each W4 word is an integer multiple of $2^{-24}$ and the difference numerator is bounded by $2\cdot7\cdot65504\cdot 2^{24}<2^{44}$. Binary64 significands of dyadic inputs fit signed 64 bits and powers of two are units at the tested primes. A sum of 8192 products of residues plus one residue stays below $2^{46}$. The checked Schur updates therefore use exactly representable integers with ordinary binary64 products and sums. The floating reduction checks its output range. Each outer block inverse is checked and the product of successive Schur determinants gives the full determinant. Reduced-precision accumulation would require a separate argument. A failed leading pivot or unlucky prime remains inconclusive. The fixed-$s$ field-operation counts follow from elimination on the activation columns, the $s$ correction rows of $P$, and an ordinary dense factorization. Bit growth and conditioning remain open for practical construction.

The [independent replay](check.py) uses exact fractions, forms full changes before evaluating their scores, and compares squared distances for all 16 masks of a width-four example. Two more examples at width 14 have repeated and zero activation columns, nonadjacent pivots and partial final blocks. I also reproduced the supplied [24 controls](../../shared/test_linear_rank.txt). The supplemental comparison below matched every entry and determinant for nine matrices. Scaling one activation column and its copies by 65521 forced three successful fallbacks. For each prime, a 389-dimensional matrix $I+uv^\top$ checked the block boundary against $1+v^\top u$, and duplicating a row failed as required.

## Selection from earlier receipts

I checked the projection order, dimensions, selected source hashes, parent hashes, common activation fingerprint, recipe-check counts, pivot indices and nonzero block products in the public records. The independent count uses the quadratic inequality for $s_*$ at both $b=0$ and $b=64$. The result agrees at these endpoints and hence throughout the possible range of activation ranks.

| Grouping | Required rank by count | Recorded certificates before this stage |
| --- | --- | --- |
| 64 rows | 1 for all 168 | 167 original and 1 after checking the activation span |
| Single rows | 1 for 72, 2 for 48, 6 for 48 | 147 original, 1 after checking the span and 13 wider |

The [activation repair](../../shared/deficiency.py) checks span on the suffix itself. The [support diagnosis](../../shared/obstruction.py) leaves seven expansion projections for a dense test, at positions 39, 47, 53, 54, 88, 89 and 145. Positions 0 and 1 already have wider witnesses and are separate retests of the original suffix. The code's use of the wider outcome to select the branch is valid on these pinned records because the two lists are disjoint. The two retests cannot increase the earlier count of 161. Every positive prior witness has the least allowed cap, conditional on the recorded data and arithmetic. The seven pending cases each require at least six.

This review checks selection and implementation. Its empirical scope ends with the earlier support diagnosis. I did not load a model, read the private factors, regenerate large response matrices or verify timing claims. Public hashes and pivot products alone cannot reconstruct those matrices. The remaining empirical question is whether the prescribed dense frame attains six in each pending case.

## Reproduction

From the project root, use Python 3.11 with assertions enabled. The [saved output](check.txt) uses only the standard library.

~~~sh
r=artifacts/tc-overnight/reviews/linear-rank
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
~~~

With NumPy available, run these additional implementation comparisons from the same shell.

~~~sh
python3.11 -B artifacts/tc-overnight/shared/test_linear_rank.py
python3.11 -B - "$r" <<'PY'
import sys
sys.path[:0] = [sys.argv[1], "artifacts/tc-overnight/shared"]
import check as chk
import numpy as np
import linear_rank as lr
for k, m, restricted in chk.CASES:
    a, b, h, _, t, det = chk.sample(k, m, restricted)
    a, b, h = (np.array(x, dtype=np.float64) for x in (a, b, h))
    for p in chk.PRIMES:
        info, got = lr.response(a, b, h, 2, restricted, p)
        ref = [[chk.reduce_q(v, p) for v in r] for r in t]
        assert np.array_equal(ref, got) and info["pivot"] == [1, 3]
        assert lr.sr.minor(got, p, lambda: None)["det"] == chk.reduce_q(det, p)
    b[:, ::2] *= chk.PRIMES[0]
    out = lr.certify(a, b, h, 2, restricted)
    assert out["failed"] == [[65521, "activation"]] and out["prime"] == 65519
    assert out["check"]["det"] == chk.reduce_q(det, 65519)
print("9 exact comparisons and 3 fallback checks passed")
for p in chk.PRIMES:
    # I + u v^T has known determinant 1 + v^T u, including every leading prefix.
    i = np.arange(1, 390, dtype=np.int64)
    u, v = i**2 % p, (p - 2*i) % p
    d = 1 + sum(int(x)*int(y) for x, y in zip(u, v))
    mat = (np.eye(len(i), dtype=np.int64) + u[:, None]*v) % p
    cert = lr.sr.minor(mat, p, lambda: None)
    assert cert["det"] == d % p and len(cert["pivots"]) == 2
    mat[-1] = mat[0]
    assert lr.sr.minor(mat, p, lambda: None) is None
print("3 block determinants and 3 singular controls passed")
PY
~~~
