# Which spaces admit exact rounding at joint rank?

**Supported under the stated conditional model.** This independent Codex audit checks
[the width tests](../../axes/network-width/README.md) at SHA-256
`decd8a7765fa626274d84a474748b4808221bd7c9d303c0c77534970298cc830`.
The [contract](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
fixes the transforms before the draw, requires adjacent scalar marginals and both
product means, and permits dependence across operands. Both private inputs are
known. The rate counts every field at two bits, including deterministic fields
and zeros. Real axes and gauges are free.

## The criterion and its quantifiers

For $|t|\le1$ the gap above the integer lower bound for an output of mean $t$
is the expectation of $Z^2-\operatorname{sign}(t)Z$. Its zero set gives the
adjacent law, using the mean at $t=\pm1$. At equality a zero target forces
a zero output.

Normalize a basis on any nonsingular row set. Each minor on nonpivot rows
becomes a full minor on adjoining the complementary pivots, up to sign.
Thus equal nonzero maximal volumes give total unimodularity (TU) after
normalization. The negative transpose of the nonpivot block with an identity
block appended gives the orthogonal complement test. Tight independent
constraints in the rounding box have determinant $\pm1$, even after adding
signed copies and unit rows. Its vertices give integer draws with the
specified pivot means and hence the full vector mean.

If volumes differ, maximum-volume pivots give entries bounded by one and a
fractional column $v$. Setting all its other pivots to zero leaves a line.
Its only ternary point is zero since any nonzero ternary point would be
$\pm v$. At mean $\epsilon v$ the total gap integrand dominates the absolute
value at the unit pivot. A unit there rules out zero gap, and magnitude at
least two pays at least its magnitude at that pivot alone. This proves the
$\epsilon$ bound. As a separate check, [the replay](check.py) takes the
13 nonzero ternary row directions in dimension three up to sign. For each
of the 1,716 choices of six distinct rows it intersects the column space
with all pairs of coordinate hyperplanes. Primitive generators fit the
alphabet on every intersection
line in exactly the 29 cases with equal nonzero maximal volumes. One passes
with maximal volume greater than one.

At $k=r$ a deterministic operand confines each decoded column or row to the
corresponding space. In the two bad bases, pairing fractional columns by a
permutation exposes one obstruction on a pivot column and the other on a
pivot row of the same product. A sufficiently small positive scale keeps both
spaces and meets both operator bounds. This handles a side chosen separately
for each target. Conversely a TU basis on either side works for every target.

**Why the universal quantifier matters.** Use the four-row $H$ in the note,
$J$ with rows $(1,0),(2,0),(0,1)$ and $t=1/24$. Split after two columns.
Both $tHJ^\top$ and $tHMJ^\top$, with
$M=\left(\begin{smallmatrix}1&2\\1&1\end{smallmatrix}\right)$, have
the same two failing spaces. For the first, keep $H$ and round $tJ^\top$.
Each input column uses only one slot. For the second, column one is
$t(1,1,2,0)^\top$. The last zero forces equal pivots in the image of $H$,
so the third coordinate rules out any nonzero adjacent draw. Row one is
$t(1,2,2)$, and the second coordinate in the image of $J$ forbids a nonzero
first pivot. Both deterministic choices fail. Yet $H/6,6tMJ^\top$ satisfy
(2) and give losses $(43/96,17/64)$ at 28 bits. Test (3) fails since column
two alone has squared length $1/24>1/48$.

## Common gauge and two random operands

For (1), equality of row spaces gives the same kernels for $Y,B'$. The map
$Yv\mapsto B'v$ identifies the intersections with the two weight kernels
because both intersections come from $v\in\ker T$. They have dimension $b-r$.
Extending on the kernels leaves $a-r$ lifts of common image directions.
With an intermediate TU space of dimension $d$ the image construction needs
$d+(a-d)+(b-r)=a+b-r\le k$ slots. The row construction needs
$d+(b-d)+(a-r)$, using the entire concatenation. Extra fields can be random
since each has an exact zero partner. The replay uses $r=1,d=2,a=3,b=2,k=4$
with both exterior spaces and both product spaces failing the test.
It checks a shear, transposition and the zero-product limit.

For (2), signed bipartite incidence after negating one set of rows is TU by
column expansion or zero column sums. The matching mixture therefore has
the required edge frequencies. The amount assigned to a term never exceeds
its magnitude. Summing over rows in slot $\ell$ spends at most
$c_\ell|Y_{\ell j}|$. The unused mass can absorb the remaining marginal
since $|Y_{\ell j}|\le1-c_\ell$. At $c_\ell=1$ the input row vanishes.
Each output row sees at most one active term. Assigning only target signs
gives the required product means even at complete cancellation.
The replay uses six equiprobable matchings, fills demands greedily and
enumerates conditionally independent input labels. It includes partial
cancellation in the second example above. Transposing a completed pair
introduces no rotation between private blocks.

For (3), after choosing the smaller active side, $r\le d$. Here $J$ denotes
an orthonormal row-space basis. The absolute column and row sums of $2TJ$ are
at most $2\sqrt d\,\|C\|_{\rm op}$ and $2\sqrt r\,\|C\|_{\rm op}$.
Both are at most $1/2$, leaving room for $J^\top/2$. For all axes one can
take $d=\min(m,n)$. For [the budget minimum](../../axes/finite-width.md)
only one minimizer per ceiling is needed. The frame reduction preserves
both upper bounds by choosing a common perturbation of zero second-cost
slope and nonpositive first-cost slope, then using concavity. Private
reductions have just one cost and ranks through three admit reflection.
Thus $d=\min(p,w_1+w_2)$ suffices there. The nuclear triangle bound excludes
$s<N_2$. Singular axes for task two give feasibility above and at $N_2$,
and compactness gives attainment.

## Prices and boundaries

* On the cycle the two entrywise sums are $9/4,5/2$ and squared norms
  $27/64,9/32$. A common shift rounds all differences adjacently. This gives
  $(117/64,71/32)$ at 128 bits. The transposed split gives
  $(97/64,81/32)$.
* For $tHH^\top$ the second raw moment is at least $3(4t)$ with
  deterministic weight and $2(6t)$ with deterministic inputs. These follow
  by integer squaring on the two pivots in each column or row. A single
  Bernoulli of mean $t$ multiplying the random factor's sign matrix
  attains both bounds while retaining the first optimum. Subtracting
  $12t^2$ leaves exactly $4t$ above the mixed second cost. At $t=1/24$
  the two ceilings are $23/48$ and $5/16$ at 32 bits. **Fixed axes matter.**
  With the first two left directions $H/\sqrt3$ and a private normalized
  Hadamard turn on task two, the nonzero blocks become
  $\sqrt3t I_2$ and $\sqrt6t I_2$. A deterministic partial identity now
  achieves both nuclear floors.
* For the [simplex](../../axes/simplex-price.md) the rank is $10+4$.
  At $N_2$ each nonzero second entry saturates a dual contraction. The ten
  distinct positive singular values therefore pin ten left axes. For the
  residual incidence matrix $K$ after the remaining isometry and a private
  rotation $R$, expand $K=(KR)R^\top$. Each column of $KR$ has 1-norm at
  most $\sqrt5\|K\|_{\rm op}=5$, so the possible saving on the lower block
  is at most $5(\|R\|_{1,e}-10)/128$ at unit scale. The top block pays
  $(\|R\|_{1,e}-10)/2$. The reviewed edge sum of 20 thus applies, with
  [strict loss in four axes](../../axes/two-product-obstruction.md).
  The incidence basis keeps each edge paired using one common Bernoulli.
  The two entrywise sums are $\lambda(165/32,55/16)$ and squared norms
  $\lambda^2(10245/4096,385/256)$. At unit scale the price is
  $(10875/4096,495/256)$. Widths 14, 15 and 116 charge 980, 1050 and
  8120 bits for different supplied shapes. At scale $1/16$ the joint
  squared norm is below $1/256<1/(16\cdot15)$, certifying (W1) at every
  feasible ceiling. These checks leave the unscaled intermediate ceilings
  undecided.

This is a partial answer to [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
Clipping, charged transforms, streaming, averaged-only means, vector codes and
nested lattices lie outside the proof. A follow-up is whether cancellation in
(2) can be charged only where it occurs to certify additional minimizers.

## Replay

Run from the checkout root. The [pinned inputs](inputs.sha256) and all four
earlier transcripts matched with Python 3.11.15. The separate
[exact checks](check.py) produced [this output](check.txt).

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
q="$x/reviews/network-width"
shasum -a 256 -c "$q/inputs.sha256"
for d in "$x/axes/network-width" "$x/reviews/frame-width" "$x/reviews/two-product" "$x/reviews/simplex-price" "$q"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
