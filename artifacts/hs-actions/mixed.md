# Two private Hadamards and an equality test

Here is a limit on trying to force identification through the
[necessary exact products for HS](../h-geometry/amplification.md).
One might put two independent copies into a larger sign Hadamard,
run its row-sum algorithm on the diagonal, then argue that replacing
just one copy by any other consistent table would change the answer.
We allow the two copies to interact at every physical cell.

Take any order $n\ge4$ admitting a sign Hadamard. Let $A,B$
independently range over **all** raw sign Hadamards of that order.
Write $x,y$ for source addresses, one on each side.
Suppose a public construction
$$
 M(A,B)=M_0+\sum_x A_x C_x+\sum_y B_y E_y
                    +\sum_{x,y}A_x B_y F_{xy}                         \tag{1}
$$
is a raw order-$D$ sign Hadamard for every pair. The coefficients are
fixed real matrices. A cell may use any Boolean operation on one
entry from each source at arbitrary addresses, even choosing the
second address after seeing the first sign.

**Obstruction.** At large dyadic $n$, a guaranteed distinction
$$
             M(A,A)\mathbf1\ne M(A,B)\mathbf1\quad(A\ne B)
$$
requires $D=\Omega(n^{7/6}/\ln^{1/6} n)$. Below this scale there
are $A,B$ differing by a single rectangular switch of area $n$
for which **all four** row-sum vectors using either table in
either position coincide.

More generally, prescribe $L\ge1$ products, each through $M$ or
$M^\top$ on an integer vector of maximum magnitude at most $n^c$
for fixed $c\ge0$. Put $R=\max(1,D/n)$. The same four-way collision
holds simultaneously if
$$
       L^2R^4\ln(2n)\big(R^2+\ln(2n)\big)\le c_0 n                       \tag{2}
$$
for a sufficiently small $c_0>0$ depending only on $c$.
The directions are fixed before seeing either table. In particular
this excludes a polylogarithmic list at near-linear width.
The [two-mask comparison](../hs-transcripts/choice.md) uses
exponentially fine weights for its identification argument.
Here the precision restriction matters even for $M(A,B)=B$.

We first prove a structural fact extending the
[affine construction analysis](../hs-transcripts/affine-lift.md).
It also gives a direct-source simulation with adaptive access.

## Few source addresses cover all interactions

Make a bipartite graph with edge $xy$ when $F_{xy}\ne0$. It has
a vertex cover of size
$$
                  9D+10240D^2/n .                                      \tag{3}
$$
If the edges form a matching there are at most $D$ of them.
In particular using a genuine mixed term at every aligned pair
of cells, with no other mixed terms, requires $D\ge n^2$.

Fix any two tables and independently sign all their rows and
columns. At a physical cell the monomials of (1) are distinct
sign characters up to fixed signs. Each mixed coefficient is an
integer multiple of $1/16$. Average the cell times its character
over the four involved signs with all others fixed. No other
monomial contains those four signs. The sum of squared coefficients
is one, so the edge count $m$ is at most $256D^2$.

Choose a real vector $z$ outside the kernels of all nonzero
$F_{xy}$ and write $v_{xy}=F_{xy}z$. For $x\ne x'$ and $y\ne y'$
put
$$
 G(x,x',y,y')=
 \langle v_{xy},v_{x'y'}\rangle+\langle v_{xy'},v_{x'y}\rangle .
$$
In the constant squared norm $\|M(A,B)z\|^2$ consider the sign
character belonging to $A_x A_{x'} B_y B_{y'}$. On each source
it involves two row signs, two column signs, or both pairs. Hence
only mixed terms paired with mixed terms can contribute. Grouping
unordered address pairs on each side gives the coefficients $2G$
times their fixed sign products, summed over pairs with the same
character.

On one source there are two possibilities.

* For distinct rows and distinct columns, the two diagonals of the
  rectangle give that character. Permuting source columns realizes
  both relative signs of their products. Indeed the pointwise product
  of the two rows contains at least two of each sign. The two
  coefficients must therefore vanish separately.
* For addresses in the same row, the same two columns in **any**
  row contribute. Their products range over all balanced signs by
  row permutations. The coefficient vector must be constant, by
  exchanging a positive and negative position. The same holds with
  rows and columns interchanged.

Apply these tests on the two sources independently. Thus $G=0$ if
both pairs have distinct rows and distinct columns. If just one
pair has a common axis, $G$ is constant as its shared index varies.
If both have a common axis, write the pairs as $x_i,x'_i$ and
$y_j,y'_j$, indexing the two parallel lines of addresses on each
side. Then $G_{ij}=G(x_i,x'_i,y_j,y'_j)$ has the form
$a_i+b_j$. Indeed it vanishes as a bilinear form on two zero-sum
spaces, so all rectangular second differences are zero.

Set aside all vertices of degree at least $n/4$. For any row or
column of the first table and any row or column of the second,
set aside both whole lines if there are at least $n^2/4$ edges
between them. These operations cost at most $8m/n+32m/n$ vertices,
since each edge occurs in four line pairs. We claim
$$
          G(x,x',y,y')=0                                               \tag{4}
$$
whenever all four labels remain. In the one-index case, a nonzero
constant requires a fixed opposite label to have degree at least
$n$. In the two-index case suppose $G_{ij}\ne0$ at the indicated
labels. Row $i$ and column $j$ of the **original** array each have
fewer than $n/4$ nonzeros, by the degrees of $x_i,y_j$. For every
$k,l$ with $G_{kj}=G_{il}=0$ we have $G_{kl}=-G_{ij}\ne0$.
This requires more than $9n^2/16$ edges from the line of $x_k$
to the two lines of $y_l,y'_l$ combined. That first line would
have been set aside. This proves (4).

For a matching, (4) holds without setting any vertices aside.
In the two-index case every row and column has at most one
nonzero, incompatible with the resulting $(n-1)$-by-$(n-1)$
nonzero subarray. The one-index argument is unchanged. Thus the
vectors on distinct edges are pairwise orthogonal, proving the
matching bound.

For the general case restrict to remaining labels. For signs $t_y$
form the Gram matrix of the vectors $\sum_y t_y v_{xy}$ indexed
by $x$. Its off-diagonal is independent of $t$ by (4).
Subtracting the Gram matrix at all positive signs gives a diagonal
matrix of rank at most $2D$. Each diagonal that can change does
so with probability at least $1/4$ for uniform signs. Fix the
other signs outside a nonzero degree-two monomial of the change.
Its coefficient remains nonzero, so one of the four assignments
works. At most $8D$ diagonals can change by taking expectations.
Set aside those $x$.

For every remaining $x$, constancy of the diagonal says
$v_{xy}\perp v_{xy'}$ for distinct $y,y'$. Together with (4)
this makes the vectors $\sum_x s_x v_{xy}$ pairwise orthogonal
over $y$ for any real $s$. A generic $s$ makes them nonzero
at every remaining incident $y$, so there are at most $D$ such
vertices. Adding them finishes the cover and proves (3).

## What can be computed from the cover

Read the source entries at the cover, and choose any completions
$A_*,B_*$ of their respective observations. Then
$$
 M(A,B)=M(A,B_*)+M(A_*,B)-M(A_*,B_*).                                 \tag{5}
$$
In fact the missing cross term contains
$(A_x-A_{*x})(B_y-B_{*y})F_{xy}$, zero on every edge.
Both varying terms on the right are now affine constructions valid
on **unrestricted** single sources.

We use the [direct-source affine product bound](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions).
For an integer input of maximum magnitude $U\ge1$, each such
product is determined by at most $6D/n$ forward or transpose
products on the order-$n$ source with integer inputs bounded by
$D^3U^2$, and at most $7D$ scalar entries. The directions and
entries are fixed by the public affine coefficients and input.
In particular the scalar entries in that bound are the nonzero
diagonal positions of a public Gram correction. They do not
depend on the product answers.

Thus after (3) direct scalar reads, a product of (1) costs at most
$12D/n$ source products plus $14D$ scalar reads, allowing unbounded
computation. This gives near-linear probes when $D$ and $n$ are
within polylogarithmic factors and the source products are cheap.
This simulation assumes direct source access. A physical entry
revealing only a product of signs need not reveal either factor.

## A minimum switch surviving the list

Identify the two source address sets and take the union of the
cover positions. This set has size at most $C nR^2$ for
$C=11000$. Choose $k$ the largest power of two at most
$n/(8CR^2)$. Under (2) it exists at large $n$ and
$k\ge n/(16CR^2)$. The $2k$ least observed rows touch at most
$2kCR^2\le n/4$ columns, so there is an unobserved rectangle
of size $2k$ by $n/2$.

Put $h=n/(2k)$ and take the Walsh tensor
$$
        W_k[i,j] W_2[a,b] W_h[p,q].
$$
Use physical permutations placing $p=0,b=0$ on that rectangle,
with the zero Walsh rows and columns positive. Replace $W_k[i,j]$
there by $T[i,j]$ for any sign Hadamard $T$ of order $k$.
Call the resulting table $S(T)$. For two rows with $p=0$ the
contribution on $b=0$ is unchanged by the Gram equation of $T$.
Against a row with $p\ne0$ it vanishes by summing over $q$.
Thus every $S(T)$ is Hadamard and all cover observations are fixed.

In (5) use $A_*=B_*=S(W_k)$ for this entire family. Across the
$L$ requests both affine terms together need at most $12LR$
product directions and $14LD$ scalar addresses. Each address on
the rectangle specifies one cell of $T$. For a forward product
sum its input on columns $(j,0,q)$ over $q$. For a transpose
product sum its input on rows $(i,a,0)$ over $a$. These projected
directions on $k$ positions have integer magnitudes at most
$nD^3n^{2c}$. Equal inner products through $T$ or $T^\top$
on the corresponding directions guarantee equal outer answers.

Choose $s$ the least power of two at least
$1000(c+10)LR\ln(2n)$, and put
$$
                 P=\left\lfloor\frac{k^2}{56LnR}\right\rfloor .
$$
We have $P\ge4s$ and $k\ge s^2$ by (2) with $c_0$ small enough.
Indeed before flooring the first ratio to $s$ is at least a
constant depending only on $c$ times $n/(L^2R^6\ln(2n))$, and
$k/s^2$ is bounded below similarly with denominator
$L^2 R^4\ln^2(2n)$. Put $t=k/s$, a power of two at least $s$.
The $P$ least queried inner rows touch at most $k/4$ columns
among the specified scalar addresses. This leaves at least
$3k/4\ge4t$ columns untouched by those rows.

We can find a signed indicator $x$ supported on exactly $s$ of
these rows perpendicular to every projected transpose direction,
and $y$ supported on exactly $t$ of the remaining columns
perpendicular to every projected forward direction. Here are
details of the [subset argument](../hs-structure/geometry.md#changing-the-output-by-an-integral-reflection).
For weight $w=s$ or $t$ on $a\ge4w$ available indices, color the
$(w-1)$-subsets by all their direction sums. There are at most
$$
           (2w nD^3 n^{2c}+1)^{12LR}<3^{w/2}
$$
colors by $D\le n^2$, $w\le n$ and the choice of $s$. If no two
sets in a color meet in $w/2-1$ points, that color has size at
most $\binom a{w/2-1}$. Indeed the matrix
$\binom{|X\cap Y|}{w/2-1}\bmod2$ is the identity within the color.
In the range $0,\ldots,w-1$ the odd values occur exactly at
$w/2-1,w-1$ by the binary expansion of $(1+z)^j$ modulo two.
The matrix factors through containment of $(w/2-1)$-subsets.
But $\binom a{w-1}/\binom a{w/2-1}\ge3^{w/2}$ by the product
formula. A pair exists and subtracting its indicators gives the
desired word.

In $W_k=W_s\otimes W_t$ the rows $(i,0)$ against columns $(0,j)$
give a positive $s$-by-$t$ rectangle. Negating it preserves row
orthogonality by the sum on the second coordinate. Permute and
sign the two axes to place this rectangle with entries $xy^\top$
on its support. The resulting two tables $T,T'$ differ by
$2xy^\top$, invisible to the projected products and all prescribed
inner scalar entries. Hence $A=S(T),B=S(T')$ give the same
answers to both affine terms whichever copy is used. Equation
(5) proves the four-way collision. The rectangle has been
repeated $2h$ times, changing $2hst=n$ entries.

For $L=1$, the term $R^4\ln^2(2n)$ is $o(n)$ whenever
$R^6\ln(2n)=O(n)$. This gives the stated power bound.

## Small example and scope

At $n=4$ take $M(A,B)=A_{x_0} B$ with
$x_0=((0,1),(0,0))$. Every cell is mixed, and the single
address $x_0$ covers all 16 edges. Start with $W_2\otimes W_2$,
negate column $(0,1)$, and switch the rectangle on rows $(i,0)$
and columns $(0,j)$. The two signed entries in each active row
cancel. Both endpoints have $+1$ at $x_0$ and row sums
$(2,2,-2,2)$ in lexicographic order. All four choices in the
two slots therefore give this same product on $\mathbf1$.

At the other extreme, $M(A,B)=A\otimes B$ has every mixed
edge and $D=n^2$. A product against coordinates $1,2,4,\ldots$
already encodes every row of a raw table by binary expansion,
so even a single affine slot escapes the collision theorem if
unbounded input precision is allowed.

The obstruction concerns a fixed construction valid on the whole
independent pair space. It gives no lower bound on computing
$A\mathbf1$ itself. An arbitrary adaptive probe tree need not
test equality through a prescribed product list, and a construction
valid only on a smaller promise may lose the sign and permutation
tests used in (4). Can one obtain an analogous cover for genuine
interactions between several probes of **the same** source?
