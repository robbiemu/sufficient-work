# Two planar slots at the supplied width

**Supported at the specified outer axes.** This internal Codex review covers
[the four-group result](../../axes/codimension/README.md) and
[angle proof](../../axes/codimension/angles.md) at [manifest](../../axes/codimension/SHA256SUMS)
SHA-256 `d476e261c1b5c4f0b7621be3cf6078149ed236e7e4a4e79480d59535f1020964`.
All pinned inputs and seven replay lines matched. The [independent checks](check.py)
use Python 3.11.15 and its standard library, with no imports from the result.

## One law for every column

In the [conditional ternary model](../../papers/shared.md#1-what-is-shared),
use one orthonormal planar coordinate system for the dot products, norm
tests and signs. The four signed groups are nonempty and partition the
$m=r+2$ rows. Their sums must be $h_i^\top z$ with fixed spanning $h_i$
and one $z$ per column, all of length at most one. Ignore axial rows.
Select unit directions with inclusion probabilities $\|h_i\|$, each
selected set having at most two members or admitting common quadrant
signs. The latter can be undone on the labels. A sum of nonaxial lengths
at most two suffices by integrality of the size-two subset polytope.
Axial gates can be independent, as can the gates scaling private columns.

The private mean is $z$ **given the selected subset**. Conditioning on the
realized weight can change it. At $h=z=(3/5,4/5)$ the product must be one.
The weight label $f=(1,1)$ occurs with probability at least $2/5$, where
a conditional private mean of $z$ would force product mean $7/5$.
With $e,g$ the two coordinate vectors, the pairs $(e,e),(f,g),(g,f)$
with probabilities $(1,2,2)/5$ work.
Columns can be joined conditionally on the common weight draw because
their constructions have identical weight marginals.

**Common quadrant.** Integrating the two parts of the threshold law gives
marginal densities $\cos L,\sin H$. For $a\le b$ the middle cell is
$\int_0^a(\cos(b-L)-\sin L)\,dL$. Order and marginals then give (1),
with determinant mean $\sin(b-a)$. For the dot product, $f$ on the
diagonal avoids double hits. Integrating the prescribed $e,g$ masses
between the row and private angles gives
$\Pr(W_t\cdot V=0)=1-\cos(t-\theta)$. Only finitely many bins are needed.

I checked both circulation cuts. Without the source the strongest cut
includes every pair internal to the chosen endpoints. The complementary
test counts all incident pairs. Dropping endpoints with negative lower
bounds handles clipping. In (2) the kernel integral is at most $AB$.
The proposed lower estimate on the right is at least
$(2-p-q+\sqrt{pq})AB\ge AB$. In (3), $A\ge1/2$ forces the worst
opposite set to be full by the sine rearrangement bound, and likewise
for $B$. Two full sets work since $\sqrt2-1<2-\pi/2$.
For a full short side the chord cost fits since
$b/2\le1-a/2$ and $a-\sin a\le a(1-\cos a)/2$.
For two small integrals the claimed gain $A^2/25$ covers the cost
$(A-h)_+^2$ by $4pq\le1+p+q$. Empty intervals also pass.

**Mixed signs.** A private quarter turn exchanges the dot and determinant
roles. Reflection reverses both label orders and the determinant sign.
At fixed determinant label, deleting a matching of forbidden cells
leaves every pair of rows adjacent to all columns collectively.
Only singleton deficiencies matter. Sending the unique positive excess
on its missing edge restores feasibility, since the other two sums
together equal the remaining mass. The $f,f$ test excludes that edge
from ever carrying excess. Minimizing opposite and then equal singles
gives both endpoints of (6). Convexity fills the interval. Enumeration
confirmed both endpoints and feasibility for 1,596 integer margin pairs
through total mass six.

I independently rebuilt (5) from its corners and margins and (1) from
triangularity, trace and margins. After clearing $4d_a^2d_bd_\theta$,
the $w^k$ coefficient is homogeneous in $p,q$ of degree $8+(2-k)e$,
where $e=2$ before swapping and $1$ after. The factor $4d_a^2d_b$ has
degree eight, and the pair for the last angle has degree $e$. With $q=1$
the degrees in $p,y,w$ are bounded by $12,4,2$. Integer interpolation
on a $13\times5\times3$ grid therefore recovers every coefficient up to
a positive factorial multiplier. Restoring $q$ by homogeneity and
substituting $1+(1+\sqrt2)x$ gave 269 direct tests and 31 with
$4a_0c_0-b_-^2$ coefficientwise nonnegative. Dropping the positive
middle terms gives a lower bound on $w\ge0$. The half-angle ratios
cover the ordered domain by interpolation and endpoint limits.

## Decoder and obstruction

The partial-sum differences round every entry adjacently. Their total
has the unique adjacent law of the planar output, so conditioning on
this total preserves the required marginals after averaging. The core
uses $2+m-4=r$ slots, hence spans both target spaces. Zero-paired
complements use $a+b-r\le k$ slots in total by rank-nullity. For the
oriented factors $A',B'$, the map $Yv\mapsto B'v$ is well defined
and invertible on the images by equality of row spaces. It matches
the intersections with the weight kernels since $XY=A'B'$. Extend
on the kernels, then match lifts of a complementary output basis.
This yields one $G$ for both tasks. All fields cost $2k(m+n)$ bits.

In task one the two extra columns are orthogonal to all six words
and have positive Gram determinant. The joint rank is eight and both
operator norms are one. The normal minors of magnitudes $1$ and
$16/65$ or $63/65$ rule out a totally unimodular image basis.
At 384 bits the first floor is $16823/2600$
and the second floors are $10358053/3380000$ and $21914319/6760000$.
Each of the ten rows has a $7/10$ peak in task one. For a fixed pair
with active probabilities $p_1,p_2$ and overlap $q$, the integer
inequality $Z^2\ge3|Z|-2\mathbf1_{Z\ne0}$ gives excess at least
$14/5-2(p_1+p_2)\ge4/5-2q$. Thus $q\ge2/5$ at the first floor,
and every fixed choice of mutually exclusive omitted rows fails.
The two singleton gates overlap on $[3/10,7/10)$, containing every
task-two planar gate. They attain $q=2/5$ for these output rows even
though both identity weight rows are always active.

The separate sum and difference argument uses ones on the two groups
and zeros on any unused pivots. Swapping names preserves the physical
state probabilities. When $X>1$ the residual B mass on $(1,0)$ is
$1-t\ge0$ and the doubled total occurs only in B. The three cases
passed 1,331 rational grid checks including degenerate state probabilities.

For [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
this proves simultaneous entrywise attainment under the stated tests,
with free fixed transforms, exact product means and a joint sender.
To infer an optimized price this way requires a qualifying frame minimizer. General
codimension two, priced transforms and other quantizers remain open here.

Run from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
for d in "$x/axes/codimension" "$x/reviews/disk"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
