# One global gap decision on a kernel line

Do we have to locate the individual small magnitudes in [the coded construction](code.md)? In the deterministic scalar **probe** model, one bit about the entire distribution suffices. The bit only needs to distinguish two fractions separated by an absolute constant. It need never name a coordinate.

Use the square half-by-half submatrix of a normalized sign Hadamard of order $2n$ as in [the line problem](line.md). Require nullity one, all positive singular values bounded below by an absolute constant, and a unit null vector $l$ with peak at most $C/\sqrt n$ and a named anchor with magnitude at least $1/\sqrt n$. Write $\tau=n^{-3}$. For some fixed choice of these constants and $0<\alpha<\beta<1$, consider the following task.

* Return zero if at most $\alpha n$ entries have magnitude **greater** than $\tau$.
* Return one if at least $\beta n$ entries have magnitude **at least** $2\tau$.
* Else either answer is legal.

**Result.** Near-linear deterministic scalar depth for this task at all dyadic widths is equivalent to near-linear deterministic scalar depth for all exact raw row sums. The direction from exact sums also works in charged time. This does not give a charged decoder of all sums from the decision bit.

## Making a nonzero difference visible

Take any two independently supplied raw sign Hadamards $A,A'$ of order $d=4^h$ and set $u=A\mathbf1-A'\mathbf1$. For other dyadic orders first double both as in [the comparison construction](threshold.md#charged-comparisons). Use the public integer code (1) of [the line argument](code.md#encoding-all-the-sums-at-once), with $J=3dL$ output integers. Clearly every $g_{y,j}$ is zero if $u=0$.

If $u\ne0$, divide $u$ in the proof by the largest common power of two. At least one resulting coordinate is odd. The outer polynomial $P$ for this parity vector has degree below $d$ and is nonzero by evaluation at that coordinate. Hence more than $2d$ of the $3d$ field symbols are nonzero. Each nonzero inner polynomial has nonzero values at more than $3q/4$ of its $q$ evaluation points, and half the binary linear forms detect each nonzero value. More than $J/4$ of the coded integers for the divided vector are therefore odd. The corresponding integers of the original code are nonzero. This uses only linearity over the integers before reduction modulo two.

Apply [the constant-gap construction](code.md#a-constant-gap-sign-construction-for-all-tests-at-once) with a second input gate to subtract the contribution of $A'$ from that of $A$. Each cell of the lifted raw sign Hadamard still uses at most one of the two unknown tables and at most one sign. Keep just the convolution chain and the first distribution over lanes, with no centers, searches or attenuation. Its output register contains $R$ copies per target of
$$
                           t g_{y,j}/(4d^2\sqrt R).
$$
Its length is $M=4LdR$, with one dummy coset. At $t=1$ the intermediate peak bounds remain absolute by the triangle inequality. In particular the output has peak at most one. One may use two separate registers for the two table products and subtract by an ordinary Walsh equation.

Let $a\ge1$ bound the total number of length-$M$ registers so far, including all auxiliaries. Add $32a$ full registers, each tied to that output. Use a fixed sufficiently large outer Walsh order $B$ as before, so $n=2B^2M$. The tie equations only change constants. In particular the residual correction proving a uniform gap recomputes each copy directly from the original output. Scaling to unit length gives $|t|\ge c/\sqrt M$ for some constant $c>0$, so every nonzero output entry is at least $2n^{-3}$ in magnitude for sufficiently large orders. The unchanged source register supplies the anchor on taking $B$ sufficiently large.

A logical register has two equal physical slots and is copied twice under half-support doubling. All unused coordinates are zero on the line. If $u=0$ at most $4aM$ coordinates can be nonzero. Otherwise just the additional copies have more than
$$
                      4(32a) R J/4=24aM
$$
entries above the upper threshold. Thus take $\alpha=4a/(2B^2)$ and $\beta=20a/(2B^2)$. In particular the count is over **all** $n$ coordinates. We do not give the solver a subset or a labelling by register.

## One diagonal execution

Run the decision algorithm with both inputs equal to the unknown $A$, simulating every query by at most one scalar read. Suppose another table $A'$ agrees on those reads. The mixed construction with inputs $A,A'$ would produce exactly the same transcript by induction, since which input supplies a sign is public. The answer on the diagonal has to be zero. The gap forces $A\mathbf1=A'\mathbf1$. Thus the transcript already determines the sums. Computing a consistent table by exhaustive search is permitted in this model. The argument also transfers any fixed certificate for the diagonal decision to a certificate for the particular sums.

The reverse implication follows by [anchored power iteration](line.md#from-products-back-to-a-line) to coordinate error below $\tau/4$ and counting approximate magnitudes greater than $3\tau/2$. Small orders can be handled by full scans and elimination. A super-near-linear scalar lower bound on this decision would [rule out HS](../h-geometry/amplification.md). No such lower bound is known here.

## Check at four

Take the raw Walsh table and its version with the first column negated. The difference of the row sums is $(2,2,2,2)$. Modulo two it vanishes. After one division the outer polynomial of [the small example](code.md#a-small-example-and-the-boundary) is the constant 6 in binary field labels. All twelve outer symbols are nonzero. This is why taking just the parity of the original difference would miss a real change.

In the short code, 96 entries are odd after division, while 176 integer entries were nonzero before division. This test uses the shorter inner code of [the component replay](code_check.py), with all sixteen binary linear forms. Run from the repository root.

~~~sh
cd artifacts/hs-actions
python3 -B - <<'PY'
from code_check import encode, Y, F
from itertools import product

def count(u):
    return sum(x != 0 for row in encode(u) for x in row)

assert count([0]*4) == 0 and count([2]*4) == 176
assert sum(x % 2 for row in encode([1]*4) for x in row) == 96
assert min(count(v) for v in product((0,1),repeat=4) if any(v)) > len(Y)*len(F)//4
PY
~~~

The small check concerns distance only. The proof specifies larger absolute constants for the number of slots and the asymptotic comparison.
