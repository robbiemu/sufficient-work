# Five axes at joint rank four

**Supported.** This internal Codex review checks the [six-row argument](../../axes/five-axes/reflection.md)
at SHA-256 `c246a686fcd84c3100512afc635fc2315fca0ceccceceb65c4b202378b07208a`
and the [application](../../axes/five-axes/README.md) at
`d616153acb4bc19df3b333c4d70f6cc7db454609afced647499eee8488d84380`
against the [plan](../../plans/five-axes.md). The [pinned inputs](inputs.sha256)
include the source manifest at
`0ff82049c37dacc55e90fc94d816c784c77051644cb4474dd0cd4839197aaf58`.
I found no missing assumption in the contraction or the conditional
all-budget result. The optimum is given by a compact minimization.
The claim does not require rounding at every initial orientation.

## One deletion

On any six surviving coordinates a four-dimensional image has at least
two independent linear dependencies. Take **any** orthonormal pair as the
columns of $V$. A zero row and any nonzero row, or two collinear nonzero
rows, admit a common perpendicular in the parameter plane. Its unit image
$u$ has support at most four, so $\|u\|_1\le2$ and $\|u\|_\infty\ge1/2$.
Local rank loss only enlarges the choice of dependencies.

In the remaining case sign and order the rows in an angular interval of
length $\pi$. At a cyclic shift negate exactly the representatives passing
through the cut. All determinants with increasing indices are then positive.
The squared row lengths sum to two. Choose the origin to put a triple of
total squared length at most one at indices $0,2,4$. For
$W=v_1-v_3+v_5$, the contributions of the odd indices after subtracting
twice the opposite determinant magnitude are
$$
 d_{01}-d_{03}+d_{05},\qquad d_{21}+d_{23}-d_{25},\qquad
 -d_{41}+d_{43}+d_{45}.
$$
These equal the determinants against $W$ of $v_0,-v_2,v_4$ respectively.
Their weighted sum with weights $(d_{24},d_{04},d_{02})$ vanishes by the
two-dimensional cofactor identity. The remaining weighted sum is twice
the sum of pairwise products of the three weights. Dividing by the
product of the three row lengths gives $2(r_0bc+r_2ca+r_4ab)$ with
$r_i=\|v_i\|_2$ and $a,b,c$ the opposite gap sines. The middle gap sine
can use the supplementary angle. By Cauchy–Schwarz and the inequality
below this is at most $a+b+c$, the normalized weighted sum of $r_i$.
At least one test (3) therefore passes. Dividing the determinant row by
$r_i$ gives the magnitudes of a unit dependency. Replacing the opposite
entry by a maximum preserves the test. Undoing the signs and permutation
preserves both norms.

Here is a check where the wrap matters. Generate the dependency space by
the two columns of
$$
 H^\top=\begin{pmatrix}
 6&4&2&0&-3&-4\\
 0&1&1&1&1&1
 \end{pmatrix}.
$$
For $V=H(H^\top H)^{-1/2}$ all determinants scale by the same positive
factor. The two squared-length sums are $405/404$ and $403/404$. Start at
$(4,1)$ and wrap $(6,0)$ to $(-6,0)$. In raw coordinates the first odd
sum is $2-7+6=1$ and the determinant equals one. Omitting the sign
change would give $-11$. The first column of $H$ divided by nine is
a passing dependency with largest entry $6/9$.

Let $u_j=\|u\|_\infty$ after an overall sign choice. On the dependency
hyperplane the reflection in $u+e_j$ followed by deletion agrees with
a map on all six coordinates sending every other basis vector to its
retained coordinate and $e_j$ to $-u_{\ne j}/(1+u_j)$. Its induced
$1$-norm is at most one since $\|u\|_1-2u_j\le1$. The image of $e_j$
has $1$-norm $13/15$ in the example. On the hyperplane the deleted value was zero
after reflection, so all Euclidean inner products survive. Extending
by the identity and iterating proves simultaneous contraction for all
vectors in every embedding, including ties, zero rows and the empty
iteration at $m=5$.

## Independent triangle proof

The source algebra checks. With its $s,p,q,\rho$, substituting
$p=2\rho+\rho^2$ and $q=s\rho^2$ recovers $4sq$ times the slack in
(6). The discriminant of the cubic with roots $x,y,z$ plus four times
the Schur expression in $xy,yz,zx$ gives the stated expansion.
The comparison function has derivative $1-p^2/t^2\ge0$ on $t\ge p$.
At the upper endpoint the remaining numerator is
$\rho(1-4\rho)(2+3\rho+4\rho^2)$.

A direct alternative avoids a separate bound on $s$. Use any triangle
with side lengths $A=y+z$, $B=z+x$, $C=x+y$ for $x,y,z>0$. Set
$s=x+y+z$ and $q=xyz$. Its area is $\sqrt{sq}$, so dividing each side
by the diameter $ABC/(2\sqrt{sq})$ gives the three sines. On clearing
positive factors (5) becomes
$$
 P=s(ABC)^2-4q(A^2B^2+B^2C^2+C^2A^2)\ge0.
$$
Reorder so $z=t$ is smallest. Put $u=x-t$, $v=y-t$, $U=u+v$, $V=uv$.
Expansion gives
$$
\begin{aligned}
P={}&V^2 U^3+t V^2(15U^2-4V)+4t^2 VU(3U^2+7V)\\
   &+8t^3(U^2+V)^2+32t^4 U(U^2-2V)+32t^5(U^2-3V).
\end{aligned}
$$
Here $U^2\ge4V\ge0$. Equality requires $U=0$ by the $t^3$ term,
exactly the equilateral case. The replay certifies the identity by
homogeneity and interpolation. Set $t=1$ and check $u,v=0,\ldots,7$
on a full grid. Each polynomial has degree at most seven in each variable.

## Equality and the next rank

The six and seven regular line sets give orthonormal columns after the
specified scaling since the doubled-angle roots sum to zero. In either
case, on any sector between adjacent perpendicular rays,
$f(u)=\|u\|_1-2\|u\|_\infty$ is superadditive by fixed coordinate signs
and the infinity-norm triangle inequality. A unit interior point is a
positive combination of the two unit endpoints with coefficient sum
strictly greater than one by strict Euclidean triangle inequality.
Thus the six-line value one at the endpoints is the minimum over
**all** unit dependencies in that plane. For seven lines the endpoint value
is $2\sqrt{2/7}(\sin(\pi/7)+\sin(2\pi/7))>2\sqrt{2/7}>1$. This rules
out test (2) on the orthogonal five-space. Other choices of reduction
in rank five remain open.

Five is minimal for the simultaneous statement by the [simplex
obstruction](../../axes/compression.md#a-four-dimensional-obstruction)
and its [earlier review](../compression/review.md). Ten fixed directions
can force the obstruction. This leaves open whether two products of
joint rank four with free private turns ever require five output axes.

## Conditional price and inner width

Use the [model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
with deterministic orthogonal outer changes, one common invertible inner
change, $\|C_i\|_{\rm op}\le1$ for each task, adjacent unbiased ternary scalars in range
and both product means correct. The sender sees both inputs and may
correlate the draws. An integer output has second moment at least
the absolute value of its mean. Thus the entrywise bounds apply
simultaneously. The nuclear triangle inequality gives impossibility below
$N_2$.

Take an orthonormal joint basis $J$. At positive private rank write
$W_i^\top=Z_i^+J^\top C_i$, where $+$ denotes the pseudoinverse.
The Gram identity gives $W_i^\top W_i=I$ and $JZ_iW_i^\top=C_i$.
At zero rank use empty matrices. Every outer orientation amounts to
choosing isometric embeddings of these three spaces because each extends
to an ambient orthogonal change. Compress each private embedding on the
transpose first, thereby decreasing the entrywise costs weakly and
preserving the two output Grams. Compress the common left embedding once
for all columns. This preserves the Grams in joint coordinates. The
[lower ranks](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection)
contract to their own width. The frame feasible set is compact and
singular axes for task two supply a feasible point at $N_2$.

For $p=r$, identity pivots suffice. For $p=r+1=5$ omit a largest
normal coordinate of the joint image. In the remaining four retain
identity pivots, making the extra row $x$ consist of negative normal
ratios in $[-1,1]$. Every private column $y$ satisfies
$\|y\|_2^2+(x^\top y)^2\le1$ by its own product operator bound. This
is exactly the hypothesis of the [common row lemma](../../axes/hyperplane/cuts.md)
checked in the [coupling review](../hyperplane-cuts/review.md).
A single row law handles both blocks, with the private outcomes sampled
conditionally on it. Pivot outputs and the extra output all round
adjacently, so equality holds entrywise. If the normal is a coordinate
vector, $x=0$ simply adds a fixed zero row.

To verify the [orbit](../../axes/network-width/README.md#contract-and-orbit),
write $A',B'$ for the oriented pair and $a,c$ for their ranks. The core
spans the image and concatenated row space of $T=A'B'$. Add $a-r$
orthonormal image complements paired with zero input and $c-r$ row
complements paired with zero weight. The total $a+c-r$ fits in $k$
since $c-r=\dim(\operatorname{im}B'\cap\ker A')$. All new centers are
in range and have identically zero products. Pad with zeros. The resulting
$X,Y$ satisfy $XY=T$, $\ker Y=\ker B'$ and
$\operatorname{im}X=\operatorname{im}A'$. The isomorphism
$Yv\mapsto B'v$ identifies the intersections with $\ker X,\ker A'$.
Extend on the kernels, then match lifts of the same complementary image
basis. This gives one invertible $G$ satisfying $A'G=X$, $GY=B'$.
The zero-rank and rank-deficient cases need no additional assumption.

The frame count is at most $3\cdot5\cdot4=60$ entries. Up to sixteen
extra-row states suffice for at most ten active private columns. All
$2k(m+n_1+n_2)$ bits remain charged, including padding. The formula
gives an exact optimization problem at each budget under free real
transforms. It leaves the rest of the [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
open, including overload, priced transforms and the broader codebook
and lattice settings. No numerical stability or runtime result follows.

## Example and replay

In the source example, reflecting with $(0,1,1,1,1,1)/\sqrt5$ and
deleting its first positive coordinate actually **increases** each
column cost. Every other supported entry starts nonnegative and grows
by $1/(16(\sqrt5+1))$. Removing magnitude $1/16$ leaves a net increase
of $(\sqrt5-2)/16$. The successful choice gives
$L=I-hh^\top/120$, $h=(1,0,1,2,3,15)^\top$. The last row vanishes.
For the six-by-four weight $X$ of the application including that zero
row and the pivots in rows $1,3,4,5$ in one-based order,
$$
 LA=XG^{-1},\qquad G^{-1}=
 \begin{pmatrix}
 -1&-2&-3&-106/15\\
 1&0&0&-1/15\\
 0&1&0&-2/15\\
 0&0&1&-3/15
 \end{pmatrix}.
$$
The determinant is eight. The input center is $G^{-1}/16$.

The [independent check](check.py) calls only the existing sampler for the
atom list. It bounds each mass below using 96 fractional bits of square
root enclosure, checks exact sums by rational radical coefficients,
packs and decodes the forty scalar fields, and verifies all scalar and
product supports and means. The thirty distinct 80-bit words use sixteen
distinct shared matrices. Undoing $L$ before computing squared errors
gives expectations $103/256$ and $1151/1920$. These are achieved at this
orientation. The example alone does not establish optimality.

The 210 projective ternary multisets are the six-element multisets of
five types. The all-zero case and six multiplicities on each of four
nonzero lines leave 185 of rank two. Enumerating signed multisets also
gives these 185 types. On the 8,008 distinct-line examples the leverage
numerator is $h_i^\top\operatorname{adj}(H^\top H)h_i$ with row $h_i^\top$.
The check verifies this equals the squared raw determinant-row norm,
tests all 48,048 cyclic lifts, and uses both triples at each of the 248
ties. With ties assigned to the even triple for counting, 714 selected
triples have a unique passing opposite index. The first index fails
3,763 times. The perpendicular counts and all 11,375 integer triangle
checks agree with the source.

Both replays matched with Python 3.11.15 and its standard library. Run
from the repository root to compare against the [transcript](check.txt).

~~~sh
set -e -o pipefail
s=artifacts/tc-followup/axes/five-axes
d=artifacts/tc-followup/reviews/five-axes
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$s/inputs.sha256"
(cd "$s" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$s/check.py" | diff -u "$s/check.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
