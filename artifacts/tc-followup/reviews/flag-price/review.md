# Checking the small-fold price and deterministic split

**Supported under the stated hypotheses.** This internal Codex AI review covers
the [local estimate and polygon](../../axes/flag-k/README.md) and the
[deterministic law](../../axes/flag-k/deterministic.md) at [manifest](../../axes/flag-k/SHA256SUMS)
SHA-256 825db9224351bb010a1b9fc1214e2210198cb297ebb87a4971206ed9a23b290a.
The [inputs](inputs.sha256) pin both texts and the earlier comparisons.
I checked the constants, equality conditions, dimensions, budget endpoints
and physical lift. Two details worth spelling out concern the shared-tail
example and the joint spectral gap.

## Slack in the local integral

The vector estimate applies separately to rows and columns by the nuclear
triangle inequality. Every entry skipped in the first matching is outside
one of those first positions, including ties with consistent ordering.
Thus the skipped mass bounds the operator perturbation by
$2e/(2-\sqrt2)$. Comparing the ordered diagonal of the matching with the
singular values gives $q\le(4+2\sqrt2)e$. The hypothesis implies
$q\Lambda\le 7h/(10000L)\le\eta/400$. In particular the first matching
must have at least $r$ entries, even if the support admits a smaller maximal
matching. The second matching preserves spectral groups since each retained
length moves by at most $q$.

For the symmetric dilation the discarded matrix has entrywise norm
$2|R|_1$ and the perturbation has maximum row and column sum at most $q$.
The two resolvent remainder terms cost at most
$(8\cdot2\cdot4+2\cdot2\cdot8)q|R|_1/v^3$. Extracting the upper block
doubles the projection estimate. The resulting constant
$96\cdot8/\pi$ is below 256. The first-order lower block follows directly
from commutation with $XX^\top$. Rows past the positive spectrum contribute
$E_{ji}/s_i$, including when $j$ exceeds the input width. Extra input
columns have zero first-order contribution. This also verifies the
$3|R|_1/\delta$ estimate at the midpoint of each positive gap.

On a tilted pair the two derivative vectors are $-(b_i/s_i)e_{\rm tail}$
and $(b_i/s_i)e_i$. The proposed scaled rotation maps them to the exact
complement and projection columns of the retained matrix. Its distance
from identity is at most $q/(s_i-q)$. This avoids dividing by the tilt.
The square root, dilation and projection remainder cost $48+4+128=180$
in units of $q|R|_1/\delta^2$.

In the gap sum each active off-diagonal coefficient is at most $L/(L+h)$.
The final gap alone saves $\eta$ per unit of discarded row mass outside
a largest tail entry. Even if the largest entry changes under column
rescaling, the unscaled mass left after removing one entry is at least
the mass outside an unscaled maximum. The column bound covers the other
omissions. A retained tail pays its full mass in the linearized sum.
The ordered length error is bounded by $\|R\|_*$ from the two signed
halves of the dilation spectrum, with arbitrary order inside ties.
Replacing lengths in the retained charge costs at most $2q|R|_1/h$.
The polar test costs at most $16q|R|_1/h$ since $R$ vanishes on the
active pivots. Together these leave at least
$(\eta-198q\Lambda)|R|_1\ge\eta|R|_1/2$.

For the example with pivots $1,1/2$ and third row $(t,t)$, write
$\rho=s_2(M)/s_1(M)$. Before subtracting the matching the two weighted
linear terms at the actual singular values sum to
$t(3-\rho+\sqrt{1+\rho^2})/2$. The displayed $(5+\sqrt5)t/4$ is the
first variation at the starting pivots. Using $\rho=1/2+O(t^2)$ changes
it by $O(t^3)$. The strict first-order saving holds.

## Support, equality and implementation

Under (5), exceeding either local threshold already costs more than
the proposed support by homogeneity. Otherwise the
[one-threshold argument](../complement/review.md#one-threshold-and-deletion)
applies. The two reflection columns bound $2F$ by the sum of $f$ at
their acute half-angles. Each half-angle is at most the corresponding
sum of the two half-angles to the coordinate line. This gives (6), including
unequal ranks. A paired plane contributes over length $\min(a_i,\lambda b_i)$
even at repeated scales. The [smaller charge](../dual-price/review.md)
also satisfies the local integral estimate by $K\le H$.

Equality at positive price forces both discarded parts to vanish.
On the bottom interval strict subadditivity excludes overlapping tilted
supports. A tilted column meeting zero or two opposite axial columns
would have positive charge on a commuting block. Each tilt therefore
meets exactly one. On the interior cosine subspace let $W$ be the polar
isometry of $QP$ from the first image to the second. The first scale
operator, $(PQP)^{1/2}$ and the second scale operator pulled back by $W$
are diagonal in both plane descriptions. Their joint eigenspace dimensions
preserve the triples even at a multiple cosine or scale. Thus a contact
pays each whole fold on a cheaper side, with either choice at a tie.
Zero folds cost nothing. Limits of deterministic contacts obey the same
constraint by compactness of the outer rotations.

In the [shared ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula)
integer outputs and product means give the two lower bounds after
subtracting $\|C_t\|_*-\|C_t\|_F^2$. The span of both images lies in
$\operatorname{im}A$. Align its axes first and extend through that image.
Lift those image axes through $LA$ and complete to an inner basis by
scaling the kernel large enough for both private inputs. This uses the
original width. The deterministic partial identity passes the target
rows, which are in range by the product operator bounds. Adjacent rounding
attains the absolute means as second moments. One weight draw and both
inputs cost $2k(m+n_1+n_2)$ bits. With free transforms, conditional
means and an unconditional budget, one supplied bit mixes adjacent
whole-plane assignments.

## Deterministic interiors

At switch $i$ the normalization gives $g\le h\le1\le L$ and
$K_0=2^{14}rL^3/(gh\gamma)$. In particular (7) gives
$64rK_0p\le1$. The bound $q\le g/256$ for the **joint** gap follows
from $q\le7rLp$ and (7) on both sides. For a nominal threshold one
must select the retained columns by the original scales. Taking
differences of consecutive projections costs at most $6R/g$ across
the two tasks. Simplicity then gives an angular error at most
$3\pi R/g\le10R/g$. The two norm perturbations and one change of scales
give (11).

The support at the switch settles both endpoints and rules out an
improvement with second excess at most $J$. Lowering the interior budget
to the entrywise excess preserves any strict improvement. For either
value of $z$, replacing $H_j$ by $|H_j|$ costs at most $20rLR/g$.
Including both allowances of $3R$ stays within $CR$. Wrong assignments
away from $i$ pay at least $\gamma$ per unit of $f$. This gives
$|f(d_i)-f(x)|\le (L/\gamma)U_0$. Inverting with $f'\ge1/2$ and
$U_0\le3CD/\kappa$ yields (12).

At $z=0$ the error is at most $K_0xy\le\min(x,y)/64$. Distinct
two-coordinate supports lose at least $\min(t_i,d_i)/8$ in the folded
triangle bound. For equal pivots this follows by subtracting
$\cos(t_i+d_i)$ from $\cos t_i\cos d_i$. For unequal pivots at most
one coordinate is shared, with at least one tail there. The permitted
deficit is at most $2K_0xy$, so the supports coincide.

Both selected coordinates persist throughout the nominal interval
$[0,1)$. Per coordinate the two angles change by at most $6R/g$ in
sum. Their sum stays below $2p$ since $R\le2xy/\kappa$ and
$K_0\ge12/(\kappa g)$. The bound $3p$ per partial costs $18pR/g$ after
the two half factors. Since $18p/g\le\kappa/2$, the $z=1$ remainder
is at least $\kappa R/2$. Reapplying (12) leaves
$\Delta\ge G(x,y)+(1-3pK_0)D\ge G(x,y)$. This handles arbitrarily
short positive shares. No lower bound on either share is needed.

## Checks and scope

The supplied transcript matched. My [independent replay](check.py)
uses rational rotations, directed square-root bounds and exact
comparisons. It checks five rectangular flags and twelve common lifts
with a kernel direction and unequal input widths. Six splits have
one angular share $2\arctan(2^{-130})$. I checked all allocations with
one interior split spending the tested budget exactly. Across the
twelve tests, including repeated endpoints, this gave 36 comparisons using
$$
 f(p-f^{-1}(z))=\sin p\,(1+z)+\cos p\sqrt{2-(1+z)^2}-1 .
$$
Eight additional lifts verify tied contacts with repeated scales.
These examples test the formulas. The proof supplies the converse over
arbitrary rotations.

For a boundary take $a=b=(1,1/2)$ with the same small positive fold
$p$ and write $w=f(p)$. At budgets $w/2,w$ the smaller or larger
plane alone attains the chord respectively. Either fixed order must
split the larger plane at one budget with $f(x)=w/2$. Then
$f(p-x)>w/2$, so the order loses. A follow-up is whether optimizing
over tied subsets and one split suffices for small folds.

This answers [weighted support](../../plans/weighted-planes.md) under
(5) without an ordering condition. The deterministic conclusion needs
(7), simple spectra and distinct switches. Arbitrary angles and the
global integral with $K$ remain open here. The
[OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
also asks for clipping, other codebooks and rate constraints beyond this
free-transform, in-range, product-unbiased case.

From the repository root with Python 3.11.15 and assertions enabled,
both transcript comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/flag-k artifacts/tc-followup/reviews/flag-price
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
