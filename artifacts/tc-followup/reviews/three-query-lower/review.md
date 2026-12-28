# Three validation gradients and the cost of the angle test

**Supported under the stated deterministic protocol.** This internal Codex
audit covers sections 3–5 of the [pinned argument](../../information/three-queries.md)
at [these hashes](inputs.sha256). The path lemma is a separate input. Its needed
outputs are exactly $r=n-1$ centered masks forming a basis of $\mathbf1^\perp$,
all ordered pairs attainable, and a strict full cutoff somewhere for each
mask. Write $m=r(r+1)/2$ and $b=\binom r2$.

## One fixed public instance

There is a geometric check of the open set. For a positive definite $T$,
factor $(V^+)^\top T V^+=XX^\top=Y$ with $r$ columns in $X$. Its rows are
affinely independent since $\ker X^\top=\operatorname{span}(\mathbf1)$.
They lie on a sphere with center $z$ given by
$$
2Xz=\operatorname{diag}Y-\mathbf1\operatorname{tr}(Y)/n .
$$
The right side is centered. Scaling $T$ by $\gamma$ scales the squared
radius by $\gamma$. At $T=\gamma R$ take the radius $a<1$. The vectors
$(X_i-z,\sqrt{1-a^2})$ are linearly independent and their Gram is (3).
Centering (3) recovers $Y$, hence $T$. Conversely the squared distances
determined by $Y$ and the unit diagonal force (3).

The prescribed blocks cost a fixed Gram of order $\epsilon^2$. Subtraction
leaves positive definiteness on a bounded open neighborhood $U$ of
$\gamma R$ for one sufficiently small $\epsilon>0$. The remaining $n$
coordinates can always be chosen orthogonal to the fixed queries. Unit
head directions and the query corrections give the intended scores up to
positive common factors. The logistic realization scales every gradient
by the same half. Doubling $h_i,u_i$ for all inputs in that model
also realizes the unscaled gradients.

## A uniform gap without exchanging limits

Choose finitely many $W=\gamma DRD$ in $U$ spanning the symmetric space.
A functional vanishing for every positive diagonal $D$ close to identity
gives a zero quadratic polynomial, so every coefficient vanishes since
$\rho>0$. By compactness there is $c>0$ such that every unit first
nonconstant coefficient $A$ in $T$ coordinates has
$|\langle A,W\rangle|\ge c$ for some $W$. Earlier constant answers depend
only on public data. For each $W$ consider the compact set of unit $B$
perpendicular to some such $A$. It excludes every multiple of $W$.

Fix one small $s>0$ keeping every segment $W+[-2s,2s]B$ inside $U$.
Some edge has cosine strictly above $\rho$ at one of $W\pm sB$.
Otherwise put $x_i=B_{ii}/W_{ii}$ and $y_{ij}=B_{ij}/W_{ij}$. Both signs
would satisfy
$$
1\pm s y_{ij}\le\sqrt{(1\pm s x_i)(1\pm s x_j)} .
$$
Adding gives equality by Cauchy–Schwarz. Thus $x_i=x_j=y_{ij}$ on every
edge, which would force $B$ proportional to $W$.

Compactness preserves a strict success at one endpoint for every such
direction after multiplying each $W$'s off-diagonals by a common factor
$1-\delta$ close to one. Call the new center $N_W$. All edges now fail
there. Near the successful endpoint choose $t$ with every edge of
$N_W+tB$ strictly away from threshold. Each equality implies a quadratic
in $t$ with nonzero constant term and there are finitely many edges.
These strict conditions persist for nearby directions and centers.
A finite subcover for each compact direction set, then a minimum over
the finitely many $W$, gives a common positive cosine gap and an open
ball about each $N_W$. Include the diagonal gap $1-\rho$ as well.

On the ball selected by $A$, fewer than $m$ replies would leave a common
unit kernel direction $B$ of the actual transcript. The shifted promised
input gives identical replies and stopping by induction, yet changes an
answer. A constant transcript already fails on the two open answer
regions. This also checks the quantifiers in the manuscript's subsequence
proof. No regularity of deterministic strategies is needed. Squared norms
of $r$ masks and $b$ differences attain $m$. On one known distinct pair
the same argument in its principal two-by-two block gives three. For a
promise covering other requests, first fix their off-diagonals slightly
below threshold and shrink the varying neighborhood.

## Bits and limits

At a strict full cutoff the centered sum has positive dot with the
witness query by equal candidate lengths. This holds for every compatible
completion, so the diagonal answers are fixed. Symmetry leaves $b$ bits.
Perturbing the $b$ off-diagonals independently at $\gamma R$ by a common
small magnitude gives $2^b$ different strings inside $U$. Reduce the
common gap if necessary. At $n=64$ the costs are 2,016 replies and 1,953
bits. The finite grid concerns **requests**. For a known countable set
of possible Grams one generic squared norm separates them all, since
each pair excludes only a proper quadratic zero set. At $\rho=0$ the
$b$ off-diagonals of $T$ alone suffice on these masks.

For jointly measurable scalar strategies with independent coins, even
pointwise almost-sure correctness on the finite grid rules out a worst-case
cap of $m-1$. Take uniform input on the bounded open strict-promise
subset of $U$, reducing the gap once more. At fixed seed, conditioning
on the transcript gives uniform measure on the corresponding affine
section almost surely. Inductively slice the current section orthogonally
to the next linear functional, fixed given prior replies. Constant
replies and stopping preserve the law. With positive probability the
section meets the chosen negative ball. It then contains relatively open
pieces with different answers by the shift above. Thus each seed errs
on positive input measure, contradicting Fubini. For bounded error on
one requested pair, omit one uniformly random difference norm and guess
its bit fairly. With $m-1$ norms the error is at most $1/(2b)$ per request.

The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks for savings on cutoff decisions. Here every ranking is already
given. The theorem addresses the [centered LESSER diagnostic](../../../tc-overnight/plans/training.md)
for a constructed family. It gives no model frequency, cutoff savings,
timing, or separate pair-contraction call count. The [archived panels](../../plans/direction-information.md)
have their own observation constraints. The [vector supplement](vectors.md)
examines what access to complete gradients changes.

## Replay

The [fraction check](check.py) uses $n=4,k=2,\rho=4/5$. Nine strict grid
pairs give an orthonormal centered basis. Sylvester's criterion after
subtracting the fixed-block trace times identity verifies six independent
threshold matrices and all eight binary strings. Their binary margin
$1/64$ is specific to the check. The uniform lower-bound gap above
remains existential. [Output](check.txt) was obtained with Python 3.15.2.
Run from the repository root.

~~~sh
dir=artifacts/tc-followup/reviews/three-query-lower
shasum -a 256 -c "$dir/inputs.sha256"
python3 "$dir/check.py" | diff -u "$dir/check.txt" -
(cd "$dir" && shasum -a 256 -c SHA256SUMS)
~~~
