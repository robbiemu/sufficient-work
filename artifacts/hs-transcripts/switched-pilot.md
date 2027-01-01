# One pilot for a switched grid with both axes hidden

Put $t=2^n$, $d=2t^2$, $J=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$.
Use independent order-$2t$ Walsh tables $P_y,Q_b$, each with arbitrary
permutations and signs on both axes. In hidden order the raw table is
$$
 A[(y,a),(b,j)]=
   \tfrac12 P_y[a,(b,\cdot)]\,J\,Q_b[(y,\cdot),j] .                 \tag{1}
$$
Indices $y,b$ take $t$ values, $a,j$ take $2t$ values and each dot
runs over two slots. Both physical axes can have arbitrary further
permutations and signs. In every panel $(y,b)$, a row selects one
of two signed rows of $Q_b$, and a column selects one of two signed
columns of $P_y$. This proves the sign property. The three stages
in (1) scale squared norms by $2t,1/2,2t$, giving $AA^\top=dI$.

**Result.** Supply $t$, scalar sign access and just the physical
positions of $n+2$ columns in one block $b_0$ whose hidden $Q_{b_0}$
column labels span its binary cube affinely. No labels are supplied.
The positions of one entire block also suffice. Deterministically
recover a circuit for the physical table in $\widetilde O(d)$ reads
and work, with $O(d(1+n))$ gates and wires. Consequently the
[charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md)
meets [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
for every bank of $m\ge1$ real inputs in $\widetilde O(md)$ exact-real
operations including discovery. This uses that selector's arithmetic
model, including large integer registers. A row pilot works by
transposition.

This handles the two-way switch at the end of the
[bilinear calculation](bilinear.md) on this layout, without source
or product access. Compared with the [rank-one pilot](../h-geometry/blocks.md),
one row class can now mix two different column blocks in its view of
the partition. The Walsh assumption permits discovery despite the
mixing. All binary calculations below use $\mathbb F_2$.

## What the pilot reveals

Dephase the signs using one anchor row and column with their corner.
Write the resulting signs as $(-1)^{f(i,j)}$ in physical positions.
Pay $O(d)$ for the anchors and at most one read per later bit. In a
fixed $y$, each column bit is affine on the $(n+1)$-bit Walsh row
labels of $P_y$. The original row signs cancel. Likewise every row
bit is affine on each $Q_b$ column cube.

If given the whole block, choose two pilot columns still equal on
the selected rows, initially empty. Read both columns in full and
add a distinguishing row on this block. Its linear part is independent
of the preceding ones, so at most $n+1$ steps give affine coordinates
on the block. Now select an affine basis of columns. Read the pilot
basis on all physical rows. Group the rows by agreement there up to
sign. This is exact on the block by affineness. Each of the $2t$
different $Q_{b_0}$ rows occurs, pairwise distinct up to sign.
Each resulting physical row class $R$ consists of $t$ rows in one
$y$, forming an affine hyperplane of its row cube. Indeed the slot
chosen is the sign ratio of two distinct Walsh columns.

Choose any one $R_*$ and group all columns by agreement up to sign
there. This costs $\widetilde O(d)$ by the same coordinate procedure
transposed on $R_*$. For its $y_*$ each of the $2t$ columns of
$P_{y_*}$ occurs up to sign on a set $K$ of $t$ physical columns,
an affine hyperplane in one $Q_b$ cube. Restriction to $R_*$ merges
exactly two Walsh characters up to sign, since their frequencies
differ by the hyperplane normal. We get $t$ classes $C$, each a
union of two unknown sets $K$ of size $t$.

## Spanning both hidden halves at once

For each $C$ we construct $\mathrm{poly}(1+n)$ columns $T_C$
spanning **each** hidden half $K$ affinely within that half. This
means every function affine separately on the two halves that
vanishes on $T_C$ vanishes on $C$.

Choose one physical row from every $R$, giving a list $W$ of size
$2t$. In any block $b$ these rows use at least $t$ distinct Walsh
row labels of $Q_b$, since every $y$ occurs. On a half $K$ at least
$t/2$ distinct linear parts remain, even after the common shift from
dephasing. Thus the map from $K$ to its bits on $W$ has rank at least
$n-1$, with fibers of size at most two. On $C$ the multiplicity is at
most four.

Start with no rows of $W$ selected. While five columns in $C$ agree
on the selection, read these five on $W$ and add a separating row,
reading it throughout $C$. This increases binary row rank, at most
$2(n+1)$ by affineness on the halves. Grouping by the short labels
at each step costs $\widetilde O(t)$ per class in total. The resulting
labels have multiplicity at most four and their support is a union of
two possibly overlapping affine spaces $U,V$ of dimensions between
$n-2$ and $n$.

Take a row basis of the evaluation matrix on the observed labels
with columns all monomials of degree at most four. Keep every physical
copy of each basis label as $T_C$. The basis hits the support of
every polynomial of degree at most four nonzero on the labels. In
particular it hits every nonempty affine cut $B$ of $U$, allowing
$B=U$. Take an affine predicate cutting out $B$ on $U$.

* If some point of $B$ lies outside $V$, multiply the predicate by
  an affine form zero on $V$ and one at that point.
* If $B\subseteq V$, its codimension in $V$ is at most three. Multiply
  the predicate by at most three affine predicates cutting out $B$ on $V$.

In either case the product is nonzero somewhere and supported on
$B$ among the observed labels. The same holds for $V$. The image of
an affine half of the true $K$ is either its whole label space or
an affine half there. Keeping all copies thus gives the desired
spanning property. The basis computation takes $\widetilde O(t)$
work per $C$ since there are only polynomially many columns in $1+n$.

## Coordinates for the circuit

The union of all $T_C$ distinguishes any two physical rows, since
their bit difference is affine on every $K$. For each $R$ choose
two rows agreeing on the columns selected so far, scan the union
on them and add a distinguishing column on $R$. As in pilot recovery
this gives $n$ affine coordinates, costing $\widetilde O(t)$ per $R$.
Keep the rows at zero and the $n$ units of each $R$ in a list $W'$.

For each $C$ read $W'\times T_C$. Take a basis of its rows and read
these rows on all of $C$. At most $2(n+1)$ suffice. Every row
relation on $T_C$ holds on $C$ by the spanning property. Thus the
basis bits give column labels $z$ on which all rows of $W'$ are
known linear forms, and interpolation in each $R$ gives every other
row. This costs $\widetilde O(t)$ per $C$ without expanding the
interpolations. The labels are injective since the full dephased
columns are distinct. They comprise two disjoint affine $n$-flats,
the images of the hidden halves.

**Finding any such decomposition.** Project onto $n+1$ coordinates
independent on the direction of the affine hull, possible by the
label count. Compute the biases of all binary linear forms on the
projection by a Walsh transform of multiplicities.

* If some bias is $\pm1/2$, its minority in the original labels is
  an affine half of one flat. This follows because each flat has
  constant or balanced values. Group the labels by cosets of this
  minority's direction. One flat consists of two complete cosets.
  The other contains either two complete cosets or none. In the
  second case take the complete cosets together as one flat. In
  the first case pair the four arbitrarily, since two parallel
  $(n-1)$-flats form an $n$-flat over the binary field.
* Otherwise all nontrivial biases vanish, since no nonzero form on
  the projection is constant. By Walsh inversion the projection is
  bijective. The original flats project to complementary affine
  hyperplanes. Each remaining label bit is therefore affine on the
  two sides of a common unknown linear test $g$. It has the form
  $u+gv$ for affine $u,v$. If all bits are affine split on any one
  coordinate. Otherwise for a nonaffine bit $h$, the matrix of
  $h(x+y)+h(x)+h(y)+h(0)$ has rank two and image spanned by $g$
  and the linear part of $v$, identifying forms with their coefficient
  vectors. Compute the matrix on units. Try its three nonzero image
  vectors as tests and keep any making every bit affine on both
  sides. One is $g$.

Grouping, transforms, affine interpolation and checking on the
observed labels cost $\widetilde O(t)$ per $C$.

## Executing the transform

Give each recovered flat $F$ affine coordinates $v$ of length $n$.
On $R\times F$ the bit in row coordinates $u$ is
$$
       c+\alpha\cdot u+\beta\cdot v+u^\top L v .
$$
Indeed it is separately affine by the reconstruction. The coefficients
come from zero and unit values on both axes in $\mathrm{poly}(1+n)$
work per pair. The linear part in $u$ takes at most four values.
All columns of $C$ came from at most two original blocks, each
offering at most two signed $P_y$ columns on this $R$. Thus $L$ has
rank $s\le2$ even if our split changed the halves.

Write $L=GH^\top$ with $s$ columns in each factor. Compute one
unnormalized Walsh transform $\widehat x_F$ per input flat. This
pair contributes to row $u$ the value
$$
   (-1)^{c+\alpha\cdot u}\widehat x_F(\beta+HG^\top u).
$$
Expand the function $w\mapsto(-1)^c\widehat x_F(\beta+Hw)$ on its
$s$ bits in Walsh characters. Add its at most four coefficients at
frequencies $\alpha+Gq$ for the corresponding characters $q$ of
$w$. Sum these coefficients over flats and do one output Walsh
transform per $R$. This uses $O(t^2)$ routing operations and
$O(t^2(1+n))$ total circuit size. Restore the physical permutations
and anchor signs. All discovery steps together take $\widetilde O(d)$
time and reads.

**A mixed class.** At $t=4$, take ordinary Walsh $Q_b$ in bit order
$(y,\mathrm{slot})$. Give $P_0$ column labels in $(b,\mathrm{slot})$
order
$$
      000,001,\quad010,100,\quad011,101,\quad110,111 .
$$
Use block zero as pilot. In $y=0$ take $R_*$ with last row bit zero.
The recovered column class with restricted frequency $01$ merges
the columns with last bit zero from blocks one and two. The two
frequencies $010,011$ coincide on $R_*$. A decoder treating this
class as an intact block would misidentify the wiring.

The initial spanning condition is substantive. On a pilot whose
labels span dimension $k<n+1$ there are only $2^k$ projective
patterns in place of $2t$, so the first grouping merges row classes.
This bounds the scope of the proof. Finding a pilot from scratch,
or handling arbitrary supplied Hadamards, remains open here.
