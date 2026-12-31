# A fixed bank can hide a switch even after the signs are returned

Could one use the [magnitude band](quotient.md) to decide equality of
two private labelled Hadamards by the [diagonal argument](../hs-actions/threshold.md#a-scalar-statistic-in-the-probe-model)?
With exponentially large integer weights one comparison suffices.
At polynomial precision there is an obstruction even if the answer
includes **both full products**, before and after signing.

Let $t$ be a sufficiently large dyadic order. Prescribe any list of
calls with two private slots $X,Y$ of order $t$. In each call the
order-$D$ table $M(X,Y)$ is affine in the entries of $X$ at fixed $Y$ and
affine in those of $Y$ at fixed $X$, with public coefficients, required to be a raw sign Hadamard for **all** pairs.
This permits constants, single entries and products of one entry
from each slot in the expansion of a cell. Matrices, orders, banks
and thresholds can differ between calls.

* A signing call uses the $1\le n\le D$ integer inputs, polynomial
  magnitude bounds and bands of [the request](quotient.md), with
  its fixed $b\ge1$. Use orders
  $D\ge D_0(b)$ so the stated existence argument applies. Charge $nD$.
* One can also request fixed integer products in either orientation,
  charging $D$ per vector, and read fixed positions of either source
  at unit cost. Input magnitudes for the extra products are at most
  $t^c$ for fixed $c\ge0$.

**Claim.** Fix $0<\sigma<1/6$. If the total charge is at most
$t^{1+\sigma}$, there exist labelled $P,Q$ differing in exactly $t$
entries such that **all four assignments** of either table to each
slot have a common transcript. The extra reads and products agree.
In each signing call the same mask works in all four cases, and
all the unsigned and signed product vectors coincide across the four
cases. This is possible even with a deterministic choice of replies
at repeated identical physical requests.

This excludes a nonadaptive equality test that must work for every
legal choice of masks. The [earlier mixed construction bound](../hs-actions/mixed.md)
gives collisions for prescribed products. Here the signed products depend on the
unknown masks. We first make all cells that can change lie in a small
part of each input in squared norm. We fix the signs there, arrange
exact collisions there and show that the masks can still be completed.

## Where can one physical column look?

Consider a single affine construction $N(A)$ of order $D$ on one
order-$t$ source. By the [affine analysis](../hs-transcripts/affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns)
each physical cell is constant or a signed copy of a source cell.
Write $C_{ij}$ for the coefficient matrix of $A_{ij}$.
There is a set of at most $7D$ exceptional **source cells** such that
in every physical column, all other source addresses used belong to
at most $32D/t$ source rows and $32D/t$ source columns in union.
These lines can change with the physical column.

In fact for any real $u$ the [diagonal correction](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions)
to the Gram of the $C_{ij}u$ shows that
$$
             \|C_{ij}u\|^2=\alpha_i+\beta_j
$$
outside at most $7D$ cells. One exceptional set works for **all**
$u$. For a given set the displayed condition is membership of the
array of squared norms in a fixed linear space, hence is defined
by polynomial equations in $u$. If each set had an equation failing
somewhere, the product of one such nonzero polynomial per set would
vanish identically.

Take $u$ to be the physical column's coordinate vector. Then the
squared norms count occurrences and at most $D$ are positive.
Mark each source row or column having more than $t/4$ positions
positive or exceptional. There are at most $32D/t$ marked lines
on each axis. For unmarked $i,j$ choose an unmarked column $l$
with a nonexceptional zero at $(i,l)$, possible since $D=o(t^2)$.
Columns $j,l$ have a common row with nonexceptional zeros in both.
The additive formula makes $(i,j)$ zero too if nonexceptional.
This proves the assertion.

## Keeping the mixed terms fixed

Take the union, on the same $t$-by-$t$ address space, of all
[interaction covers](../hs-actions/mixed.md#few-source-addresses-cover-all-interactions)
and the prescribed source reads. Its size is at most
$11000t^{1+2\sigma}$ by the bound $9D+10240D^2/t$ per construction.
Let $k$ be the largest power of two at most
$t^{1-2\sigma}/(8\cdot11000)$ and $h=t/(2k)$.
The union has entries in at most $t/4$ distinct columns when
restricted to its $2k$ least touched rows.
On an untouched rectangle of these rows and $t/2$ columns use the
[embedded table](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list)
$S(T)$ for an arbitrary order-$k$ sign Hadamard $T$. Explicitly use
the rows $(i,a,p)$ and columns $(j,b',q)$ of
$$
                 W_k[i,j] W_2[a,b'] W_h[p,q]
$$
with $p=0,b'=0$ on that rectangle and replace $W_k[i,j]$ there by
$T[i,j]$. Here $W$ is raw Walsh. The Gram equations hold by summing
on $q$ against rows outside $p=0$ and using the Gram of $T$ inside.

Write $A_*=S(W_k)$. For $X=S(T),Y=S(U)$ we have
$$
       M(X,Y)=M(X,A_*)+M(A_*,Y)-M(A_*,A_*).                    \tag{1}
$$
Every mixed coefficient has at least one address covered, so the
missing cross difference vanishes. The first two terms separately
are universal affine constructions on a full order-$t$ source.
On restriction to $T,U$, each physical cell is constant or one
signed copy from $T$ or $U$. Indeed two varying terms at one cell
would give three distinct values by independence.

Apply the physical column assertion to each of these two affine
terms. Project addresses inside the rectangle to $(i,j)$ of the
inner table, and project marked lines meeting it to their inner
row or column labels. Keep all exceptional cells so projected in
a forbidden set. Thus far its size is $O(t^{1+\sigma})$.

## Choosing where to fix signs

Let $\kappa=1/2-3\sigma>0$. Choose $s$ a power of two within a
factor two of $t^{1/2-2\sigma}$ and put $v=k/s$, so
$v=\Theta(\sqrt t)$. Choose **independent uniform subsets** $I,J$
of the $k$ inner rows and columns of sizes $4s,8v$ respectively.
The eventual switch will use only $s$ rows of $I$ and $v$ columns
of $J$.

For a signing call mark each physical input position whose physical
column has a projected marked row in $I$ or projected marked column
in $J$ in either affine term. Its marking probability is
$O((D/t)(s+v)/k)$. For calls with identical order, bank and
thresholds use the union $V$ of these positions, and share one
independent fair sign word $\xi$ across those calls. Choose all
such words on **all positions**, independently of $I,J$. Only
their entries on $V$ will be fixed. Counting each distinct bank
with its thresholds and order once, the expected sum of
$\|x_V\|^2/\|x\|^2$ over all nonzero inputs is at most
$$
         O\left(\sum_{\rm calls} n(D/t)(s+v)/k\right)
                      =O(t^{-\kappa}).
$$
This uses a union bound within each group of calls. With probability
$1-o(1)$ every ratio is at most $t^{-\kappa/2}$.

For every signing call, prescribe the products on $x$ and
$x\odot\xi$ for all inputs. Together with the extra products,
use (1) and the [direct-source affine bound](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions).
For each vector the two terms together need at most $12D/t$
bounded integer product directions on the order-$t$ source and
$14D$ source addresses. These choices depend on the construction
and the full word where used, independently of $I,J$.
Project the addresses in the rectangle to the forbidden set.
Project the directions to $k$ coordinates by summing over copies
of $j$ for forward products and of $i$ for transpose products.
These are $O(t^\sigma)$ directions with polynomial integer entries.
Agreement on the projected products and the forbidden cells
therefore suffices for agreement on every prescribed product.

The forbidden set still has size $O(t^{1+\sigma})$. By independence
its expected intersection size with $I\times J$ is
$O(t^{1+\sigma}sv/k^2)=O(t^{3\sigma})=o(v)$.
With probability $1-o(1)$ one can drop at most $4v$ columns from
$J$ to avoid all forbidden positions against $I$. Keep the
**original** $V$ throughout.

One more event holds with probability $1-o(1)$. For each physical
row and nonzero input write the contribution from fixed signs
in units of $\|x\|$ as
$$
       c+\sum_{ij}a_{ij}T_{ij}+\sum_{ij}b_{ij}U_{ij}.
$$
Each coefficient is a sum of signed $\xi_l x_l/\|x\|$ on a
separate group of positions $l\in V$, by the cell description
after (1). Conditional on $I,J$ these groups are fixed. The sign
tail bound and a union bound over polynomially many coefficients
show that each square is at most $O(\ln t)$ times the sum of
the squared weights in its group. Consequently we can fix all
choices so far with
$$
       c^2+\|a\|_F^2+\|b\|_F^2=O((\ln t)t^{-\kappa/2})            \tag{2}
$$
simultaneously and enough columns remaining in $J$.

## The switch and its placement

Find a signed indicator $r$ on $s$ rows $R\subset I$ perpendicular
to every projected transpose direction, and $w$ on $v$ remaining
columns $C\subset J$ perpendicular to every projected forward
direction. For completeness, for a desired weight $m=s$ or $v$
on $a_0\ge4m$ available positions, color the $(m-1)$-subsets by
their sums in all the directions. This takes
$\exp(O(t^\sigma\ln t))<3^{m/2}$ colors since $s/t^\sigma$
grows as a positive power. If no two members of one color meet in
$m/2-1$ positions, the matrix
$\binom{|E\cap F|}{m/2-1}\bmod 2$ within that color is the identity.
Indeed the odd values for intersection sizes up to $m-1$ occur
just at $m/2-1,m-1$ by expanding $(1+z)^j$ in binary powers
over $\mathbb F_2$. Factoring through incidences of
$(m/2-1)$-subsets gives size at most $\binom{a_0}{m/2-1}$.
The ratio $\binom{a_0}{m-1}/\binom{a_0}{m/2-1}\ge3^{m/2}$ rules
this out for all colors. Subtract the two indicators in a
successful color.

Use signed permutations of $W_s\otimes W_v$ to make $R$ the rows
$(i,0)$ and $C$ the columns $(0,j)$, with row signs $r$ and column
signs $w$ there. Call the resulting table $T_+$, and negate the
rectangle $R\times C$ to get $T_-$. This preserves orthogonality
by the sum on $j$ against any outside row. We have
$T_+-T_-=2rw^\top$, invisible to the projected products. Hence
$P=S(T_+)$ and $Q=S(T_-)$ already give agreement on every
prescribed observation, including $x\odot\xi$. They differ at
$2hsv=t$ cells.

No physical cell outside $V$ in a signing call can change under the
switch, by the marked lines and avoidance of forbidden cells.
Thus **every extension** of the signs on $V$ gives agreeing signed
products. Varying one slot at a time in the product on $x\odot\xi$
also gives
$$
          \sum_{R\times C}a_{ij}r_i w_j
          =\sum_{R\times C}b_{ij}r_i w_j=0.                       \tag{3}
$$
These statements hold for any of the remaining placement choices.

Choose those placements so the fixed signs contribute little on
every physical row. For each array $a$ or $b$, say $a$, we can
simultaneously bound its contraction against $T_+$ outside
$R\times C$ by $O(\ln t)\|a\|_F$. Here are details.

1. Fix arbitrary bijections on the complementary row and column
   sets. Randomly permute the roles within $R$ and within $C$.
   For any column $j\notin C$, the unsigned Walsh entries on $R$
   form a uniform balanced word since a nonconstant character is
   being permuted. The inner sum with weights $a_{ij}r_i$ is
   $O(\sqrt{\ln t})\|a_{R,j}\|$ in absolute value simultaneously
   for all arrays and columns with positive probability. The same
   holds for rows outside $R$ against $C$ with weights $a_{ij}w_j$.
   Conditioning fair signs on balance costs a factor at most
   $k+1$ in each tail probability, so the union bound suffices.
2. Choose independent column signs outside $C$. The sign bound
   applied to the first inner sums controls $R\times C^c$ by
   $O(\ln t)\|a\|_F$. Simultaneously each row $i\notin R$
   summed on $C^c$ is bounded by
   $O(\sqrt{\ln t})\|a_{i,C^c}\|$ before its row sign.
3. Choose independent row signs outside $R$. Apply the sign bound
   to the row sums on $C$ from step 1 and on $C^c$ from step 2.
   This gives the stated estimate on the two remaining rectangles.

At each stage one fixes a successful choice over all polynomially
many tests. By (2) and (3) the normalized contribution from $V$
is everywhere at most
$\delta=O((\ln t)^{3/2}t^{-\kappa/4})$.

## Completing the replies

Take independent fair signs off $V$ in one call. Each normalized
response has second moment at most $1+\delta^2$ and absolute mean
at most $\delta$. The selected subsets agree across the four
assignments by the unsigned products. Markov gives probability
at least $(\eta_D-\delta^2)/(1+\eta_D)$ for the band inequality,
also valid if its baseline vanishes. Here $\delta^2=o(\eta_D)$
uniformly since $D\le t^{1+\sigma}$. Peak failure costs at most
$2nD\exp(-(B_D-\delta)^2/2)$, smaller for large enough $D_0(b)$.
Zero inputs are automatic. Thus a successful extension exists.

Within calls sharing a bank, order and thresholds, connect two
calls if their physical tables coincide for some pair of assignments,
possibly the same one. For every extension they give identical response
vectors across such an edge, by agreement across assignments and
equality at the coincident table. The same extension therefore
works throughout a connected component. This proves consistency
even at repeated physical requests.

## Example and scope

Take $P=W_4\operatorname{diag}(1,-1,1,1)$ in binary order and
switch rows $0,2$ against columns $0,1$ to get $Q$. Use
$M(X,Y)=\left(\begin{smallmatrix}X&Y\\X&-Y\end{smallmatrix}\right)$.
Repeat $(1,1,1,0)$ in both input blocks and $(1,1,-1,1)$ in both
mask blocks. All four assignments give unsigned product
$(2,6,-2,2,0,0,0,0)$ and signed product $(-2,2,2,6,0,0,0,0)$.
At threshold six the sole selected row contributes four against a
baseline of six. Keeping the all-positive mask would instead give
36. Here cancellation on the switched columns leaves the other
positions available to improve the subtotal.

The result concerns what the specified answers alone can force.
It does not bound a solver's internal adaptive probes or a decoder
choosing new constructions after seeing previous replies.
In particular [amplification](../h-geometry/amplification.md)
still gives exact bounded products in probes. Whether sharp HS
itself gives the band guarantee in probes remains open here.
