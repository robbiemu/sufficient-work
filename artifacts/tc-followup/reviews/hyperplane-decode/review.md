# Audit of the hyperplane decoder at the supplied inner width

**Supported in the conditional model.** I checked [the theorem and examples](../../axes/hyperplane/README.md)
at SHA-256 `369bb403f2ded532c122287a963fd890df02827603f8ba743c1f35e2363bb819`
and [the sampler](../../axes/hyperplane/law.py) in [the manifest](../../axes/hyperplane/SHA256SUMS)
at SHA-256 `614cfb422b76f108a4f3718a04479a887e03947680f94e4bc20b190c49521e56`.
This internal Codex review uses the [independently checked one-row lemma](../hyperplane-cuts/review.md).
Both upstream replays matched. I found a low-level input caveat below.
It does not affect `rounds`.

## Attainment and its quantifiers

Fix the axes before sampling. For integer $Z$ of mean $t$,
$\mathbb E Z^2\ge\mathbb E|Z|\ge|t|$. At $|t|\le1$, equality requires and
is attained by adjacent rounding, including a deterministic zero at $t=0$.
Summing over entries of the two products gives $D_i\ge F_i$. The nuclear
triangle inequality on single entries gives $F_i\ge N_i$. Singular axes
for task two put $F_2=N_2$.

Let $T$ be the whole oriented target of rank $r$. Each column belongs to
one task and has norm at most one. In full row rank the identity times $T$
works directly. In codimension one choose a nonzero normal $h$, drop row
$d$ with maximal $|h_d|$ and retain rows $P$. For $x=-h_P/h_d$,
$T_{d,:}=x^\top T_{P,:}$ and $\|x\|_\infty\le1$. Taking $X_P=I_r$,
$X_{d,:}=x^\top$ and $Y=T_{P,:}$ recovers every column from its retained
part $y$. Its squared norm is exactly $\|y\|^2+(x^\top y)^2$, the
hypothesis of the lemma. One rounded row serves the entire family. The
retained products are precisely the private labels and the remaining
products have the required adjacent laws. This attains both $F_1,F_2$
at **every** orientation, with the chosen gauge allowed to depend on the
oriented pair.

For $A'=LA$ and $B'=B\operatorname{diag}(R_1^\top,R_2^\top)$ let
$a,c$ be their ranks. The rank factorization through $r$ slots already
spans the image and row space of $T$. Complete the former inside
$\operatorname{im}A'$ using $a-r$ orthonormal columns with zero
counterparts, the latter inside $\operatorname{row}B'$ using $c-r$
orthonormal rows with zero counterparts. These are in range and add
zero on every draw. There is room since
$c-r=\dim(\operatorname{im}B'\cap\ker A')\le k-a$. This works with
no core when $r=0$ and permits unused all-zero slots.

For the completed matrices, equal row spaces make $Yv\mapsto B'v$ an
isomorphism of the images. Equality of products identifies their
intersections with $\ker X,\ker A'$. Extend the restriction to an
isomorphism of these full kernels, each of dimension $k-a$. The maps
agree on the overlap. Match lifts through $X,A'$ of a basis complementary
to $\operatorname{im}T$ in $\operatorname{im}A'$ to finish an invertible
$G$ with $A'G=X$ and $GY=B'$. Thus no new inner slot or separate private
gauge is implicit.

Under $m\le r+1$ these facts give infeasibility below $N_2$ and a compact
minimum of $F_1$ at $F_2\le b$ otherwise, identical to the actual minimum
of $D_1$ at $D_2\le b$. The [frame reduction](../frame-width/review.md)
can shorten this search. The axes may change with $b$. Exact elimination
requires suitable exact input data including the ceiling. The argument
does not compute all minimizing orientations.

## Complete decoder checks

The [replay](check.py) forms both full decoded factors and multiplies
them. It checks every scalar and product mean, all supports, positive
masses, normalization, expected squared norms and the charge $2k(m+n)$.
The independent-bit comparison alone allows excess at a specified
zero output. For the [small example](../../axes/hyperplane/README.md#a-small-price-for-independence)
the dependent law gives mass $15/119$ to both shared bits being on.
Independence gives $1/17$. The first positive contribution must occur
with probability at least $25/371$ and can cancel only on a joint hit.
A mean-zero ternary output assigns equal probabilities to $-1$ and
$1$. This costs at least $2(25/371-1/17)=108/6307$. A separate
seven-row table crossed with an independent one-hot second column attains
the excess with all marginals intact. This comparison fixes the centers.

* A six-pivot signed example includes a unit, a zero, a unit-length target
  column and exact cancellation. Each of the ten joint projections onto
  the shared row and one column agrees with running that column alone.
* For a direct sum of coordinate blocks, use one basis per block. The rank
  is the sum of the block dimensions, so stacking the retained rows
  spans the target row space. The length bound survives restriction.
  Independent block laws work because each product row depends on just
  one block. The replay combines two hyperplanes and one full coordinate
  with two zero output rows, both types of complement and one padded
  slot. It verifies a common shear and distinct private axis changes for
  $(m,k,n_1,n_2)=(9,8,2,4)$ and $(a,c,r)=(6,6,5)$. All 960 outcomes
  give adjacent products at 240 bits.
* Two overlapping extra rows $(1,1),(1,-1)$ after $I_2$ behave differently.
  The input columns $(1,\pm1)^\top/4$ yield outputs of squared norm
  $3/8$. Only the zero input word gives adjacent outputs at those
  pivots. The two-column input matrix is invertible. Using it as $G$ gives
  centers $T,I_2$ and achieves $(5/8,5/8)$ at 24 bits. This tests the
  distinction between a failed pivot choice and an unattainable target.

## A transpose boundary inside the two-task model

For $n\le r+1$ apply the same construction to $T^\top$ when all whole
rows of $T$ have norm at most one. This holds in every orientation if
$\|C\|_{\rm op}\le1$. Transpose the two random factors back in reverse
order and split the private columns only afterwards. The result still
has one shared weight. No cross-task rotation occurs.

Separate task bounds alone can fail the hypothesis. Use $m=4,k=2$,
$Y=[I_2\ (1/4,1/2)^\top]$ and $X$ with first row $(1,-1/2)$ followed
by three copies of $(0,1/4)$. Put the first column of $XY$ in task one.
It has length one, and task two has squared Frobenius norm $31/64$.
The first concatenated row $(1,-1/2,0)$ has squared length $5/4$.
For the proposed law on the last input column $(a,b)$ the state
$(1,0)$ has mass $\sqrt{2/7}-1/2>0$. It forces the last entry of the
first output row to be one, contradicting adjacency at zero.

A different law works at the same centers. Draw $(a,b,c)$ uniformly from
$000,001,010,111$. Use $(1,-c)$ as the first weight row. For all other
rows use $(0,v)$ with the same independent bit $v$ of mean $1/4$.
Then $a-bc=0$ identically and $\mathbb E[bv]=1/8$. The eight outcomes
achieve $(0,73/64)$ at 28 bits. How much can changing the common law
enlarge the set of admissible whole rows?

## Original scale at width 14

The [incidence example](../../axes/two-product-obstruction.md#one-budget-and-two-products)
has ten independent top directions from task two and four bottom
directions since $DD^\top=5I-\mathbf1\mathbf1^\top$. Its squared
operator norms are $1/4+5/128^2$ and $100/256$. Thus $m=r+1=15$,
and width 14 is necessary by rank and sufficient by the theorem.
The [endpoint lower bound](../simplex-price/review.md#prices-under-conditional-product-means)
and the identity orientation give $(10875/4096,495/256)$ at the
second floor. In the source transcript's “floor pair” the first
component is the constrained price at $N_2$. The individual nuclear
floor is smaller, $N_1=3+\sqrt{4101}/32-10245/4096$, from six singular
values $1/2$ and four $\sqrt{4101}/128$.

For the specified rotation I built the complete target in task order.
With zero-based indices omit 13 and retain $(0,14,10,11,12,1,\ldots,9)$.
The rotated normal gives $x=(3/5,-4/5,-1,-1,-1,0,\ldots,0)$.
The unequal nonzero normal magnitudes exclude the [TU criterion](../../axes/network-width/README.md#a-basis-criterion-in-the-specified-coordinates).
For $A$ with first fourteen rows $I_{14}$ and last row equal to the negative sum
of the four bottom pivots, $Q=(LA)_{P,:}$ is invertible. The replay
checks $XQ=LA$ and $QB=Y$, giving $G=Q^{-1}$.

The twelve core atoms crossed with ten common-threshold outcomes for
the nine remaining pivots give 120 full outcomes. The rotated pair at
980 bits is $(58727/20480,2507/1280)$. The two rotated rows have disjoint
support before rotation. Their combined absolute sum in each task grows by a factor $7/5$,
raising the two prices by $(17/80,1/40)$. The identity pair strictly
dominates this one. Attainment at the rotated axes gives no claim of
efficient or optimal intermediate axes.

## Exact implementation and limits

The sampler inverts the subset probabilities by successive differences.
For each column the lower-bound circulation first adds incoming minus
outgoing lower flow as supply, then routes it by breadth-first residual
paths. The graphs have no opposite original arcs, so reverse residual
capacity plus the lower bound recovers each flow. Shortest augmenting
paths terminate even with real capacities. At each state the two sides
lay intervals consecutively from zero with equal total length, hence
identical covering counts modulo the state mass. Half-open intervals
handle ties and wraps. Missing marginals fit in inactive states by the
lower bounds. The special bit is determined by the signed imbalance
of transmitted labels. Dropping its endpoints cannot change those
labels. Taking all column endpoints together gives at most $1+2rn$
pieces per state.

Within one call, rational square ratios identify equal square classes.
After adjoining the relevant prime roots successively, the independent
sign changes distinguish square-free monomials. A new prime root in
the previous field would be a common sign eigenvector and thus a
rational multiple of one monomial, impossible by prime parity. This
justifies coefficientwise zero tests and eventual sign separation by
dyadic bounds. Representatives can differ between calls. The replay
independently reduces each mass to square-free integer radicals by
trial division, multiplies such forms across blocks, checks every
subset hit probability by squaring and uses one-sided $2^{-256}$
bounds for positivity. All tests separated, including cancellation
below $2^{-106}$ from $(15+4\sqrt{14})^{22}$.

Use `rounds` for nonempty rational rows and families. It normalizes
integers and fractions. Calling the internal helper `states((0,))`
directly encounters a float in the ratio and raises `AttributeError`.
`states((Fraction(0),))` and `rounds((0,), [(0,)])` work. The replay
keeps this small input. Empty cases use the trivial mathematical law.

The $O(r2^r)$ edge bound per column leaves up to $2^r$ states, many
radical terms per mass and potentially expensive comparisons. The
code enumerates a law. It supplies no fixed random-bit budget or
runtime guarantee. The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
also asks about clipping and other quantizers. This result covers
adjacent ternary means and exact product means, deterministic free
axes, charged scalar fields and a sender seeing both inputs.
Streaming, priced transforms, averaged-only guarantees, vector and
nested-lattice quantization remain outside this audit.

## Replay

Run from the repository root with Python 3.11.15 and the standard
library. The [inputs](inputs.sha256) and [transcript](check.txt)
use no random seed.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
for d in "$x/axes/hyperplane" "$x/reviews/hyperplane-cuts" "$x/reviews/hyperplane-decode"
do
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  shasum -a 256 -c "$d/inputs.sha256"
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
