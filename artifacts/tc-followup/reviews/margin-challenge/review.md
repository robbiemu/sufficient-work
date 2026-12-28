# Fixed scores and the matched cosine gap

**Supported under the stated promises.** This internal Codex review checks
[the endpoint](../margin-geometry/endpoint.md) and
[the cube protocols](../margin-geometry/cube.md) at the
[pinned revisions](inputs.sha256). Write $h=\rho+\delta$ and $d=\rho-\delta$.

## Strict loss

A strict full cutoff at equal lengths exposes $p_i$ with positive value.
Indeed the selected sum beats every other sum and the pool average after
scaling by $k$. This excludes zero and positive multiples. In the proposed
rotation, parallel ties can only be opposite pairs. They preserve the sign
count, and a generic second direction separates all other crossings. The
count reaches a balanced split since the endpoints have complementary
counts. Its separating $x$ need only define a direction. Nonzero projections
force $Qx\ne0$, and the contrast coefficients have absolute sum
$2k(1-k/n)$, giving the stated uniform $\nu>0$.

Here is an independent check of the loss. Take the low-within, high-across
labeling for the two sign groups of sizes $p,q$. Let $A,B$ be the respective
means of the **normalized** updates, positive group first. Set
$D_j(d)=(1+(j-1)d)/j$. Projection onto $Qx/\|Qx\|$ gives, for all $s,t\ge0$,
$$
\nu^2(s+t)^2\le\|sA-tB\|^2\le D_p(d)s^2+D_q(d)t^2-2hst .
$$
Increasing the margin by $e=r\nu^2/(r-1)$ reduces the last expression by
$e((s+t)^2-s^2/p-t^2/q)\le\nu^2(s+t)^2$ by Cauchy–Schwarz. It stays
nonnegative. The cross coefficient is negative, so its determinant must
be nonnegative. This is exactly the [balanced obstruction](../../information/margin.md)
at $\delta+e$, giving $\delta\le\delta_*-e$ at fixed data.

The [independent replay](check.py) samples half-integers and centers
$b_a(260)-16b_a(0)$ over the 64 rows. The extremes nearest zero are
$-2875/8$ and $2925/8$ before the factor $\epsilon/C$, with 31 and 32 masks.
The query Gram gives $\|Qx\|^2=514$. The positive loss bound scales as
$\epsilon^2$, consistent with a supremum across changing public scores.

## What 64 and 94 count

Let $T=\gamma U$ with known $\gamma$, $x_i=U_{ii}$ and $\delta=1/320$.
Assume $|U_{ij}/\sqrt{x_ix_j}-\rho|\ge\delta$ for every $i<j$. The
entry limits $0<d\le U_{ij}\le h$ force high when $x_ix_j<1$ and low
when $x_ix_j>1$. Equality leaves two exact endpoints. One linear reply
packs these bits after the 63 diagonals.
Squared norms of combinations of updates are admissible via the centered
mask matrix $V$. On the unit clique or a reciprocal block after polarization,
division of a pair exponent by 126 gives the sum of squares as quotient
and the index sum as remainder since $i+j<126$. Their uniqueness prevents
carries. On a three-vertex block the four possible intervals are disjoint
since $12\delta>8\delta$. Thus a clique
with edges costs one, reciprocal blocks cost one at sizes two and three
and two thereafter. Disjoint vertex sets give at most 31 extra replies.

The replay uses a two-vertex clique, a $2\times2$ block, a star and 27
isolated pairs. It checks all 128 assignments on the first seven edges,
cycling those bits on the isolated pairs, in both reciprocal orientations
and at both extremes of the forced entries. All 512 cases decode with 64
linear replies or 94 norms. These upper bounds allow exact reals and
unrestricted coefficient sizes.

## Why both restrictions matter

Take constant diagonal $c=321/320$ and constant off-diagonal $z$. All
three choices below satisfy the same public data by the
[Schur estimate](../../information/margin.md). The largest entry is $c$
and the least eigenvalue is $c-z>1/320$.

| $z$ | Cosine | Effect when $x_ix_j=c^2>1$ |
| --- | --- | --- |
| $cd$ | $d$ | Low inside the promised cube |
| $h$ | $257/321$ | High inside the cube with smaller gap $1/1605$ |
| $ch$ | $h$ | High at matching gap outside the cube |

The cube contains a neighborhood of $\gamma R$. Hence the
[2,016 lower bound](../../information/three-queries.md) applies to the
subset satisfying some sufficiently small gap. The center itself lies
on the threshold. The 1,953 fixed-length bits still follow at
$1/320$ from the unit-diagonal endpoint family. One exact real can
encode its entire answer string. The cost over **all** compatible
Grams at $1/320$ remains open. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks about cutoff savings, while these protocols start with all scores given.

## Replay

Run from the repository root with Python 3.11.15 and its standard library.
The three input transcripts and the [new transcript](check.txt) match.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
g="$x/reviews/margin-geometry"
r="$x/reviews/margin-challenge"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/three_check.py" | cmp - "$x/information/three_check.txt"
python3.11 -B "$g/check.py" | cmp - "$g/check.txt"
python3.11 -B "$g/cube.py" | cmp - "$g/cube.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
