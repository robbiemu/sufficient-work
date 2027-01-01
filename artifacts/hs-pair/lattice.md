# Dividing combinations of matched products

A signed transversal of a perfect matching has one entry $+1$ or $-1$
and one zero on each edge. Suppose a call returns **any** such word and
its exact product by a supplied sign Hadamard. Can several calls on
larger tables supply the prescribed binary digits used by the
[exact product reduction](../hs-safe/align.md#one-pass)? A difficulty
with parity alone is that one can **divide** combinations of the
products after seeing the words. For example two sign vectors agreeing
except at one position give a unit vector by subtraction and halving.

Here is a round bound allowing all such divisions. It also applies to
synthesizing the all-ones input itself. The unrestricted scalar probe
question remains open.

## Calls and the bound

Let $A$ be a raw sign Hadamard of dyadic order $n\ge4$. In one call pick
an even dyadic $q$, a raw order-$q$ Hadamard $K_j$ for each site $j$,
and a signed permutation of the $n$ sites for each channel $r$. Use
$$
 M[(r,i),(j,a)]=K_j[r,a]\,d_{r,j}\,A[i,\pi_r(j)],\qquad d_{r,j}\in\{\pm1\}.
                                                                    \tag{1}
$$
This is an order-$nq$ sign Hadamard by summing first over $a$ and
then over $j$. One entry uses one source sign. Match the $nq$ input
seats **arbitrarily**, including across different $j$. A transversal
$z$ gives the $q$ known directions and products
$$
 x_r[\pi_r(j)]=d_{r,j}\sum_a K_j[r,a]z_{j,a},\qquad A x_r .
$$
Also allow $q=1$, a direct call on a signed column permutation of $A$.

Use $b$ batches, choosing all requests of a batch before seeing any
of its replies. Later requests may depend on everything observed,
including the numerical products. A reduction must work for arbitrary
legal choices of the returned words at each call. The requirement here is
that the **rational span of the directions** contain a prescribed input
outside at most $e$ sites chosen after the answers. This allows fixing
those sites separately, for instance by reading whole columns. All
coefficients may be chosen at the end, with no size bound. Allowing
real coefficients for this exact containment gives the same test by
linear algebra over the rationals.

Let $k\ge 1+\sum q$ bound the total channels plus one along any run. Put
$$
 s=\left\lceil k+k\log_2(k\sqrt k)\right\rceil,\qquad g=1+2k^3 .
$$
For the all-ones input, or any prescribed full sign input, a necessary
condition is
$$
               \frac n4 \ \le\ (e+1)(1+gs)^b-1 .                     \tag{2}
$$
With polylogarithmic $k,e$ this requires
$\Omega(\log n/\log\log n)$ batches. The same bound holds for an
indicator with one mark per block of a prescribed partition into
four-site blocks, even if $\mathbf1$ is added to the span for free.
In this indicator version it suffices to require that the combination
take **integer values of the right parity** on the retained sites.
The coefficients themselves can still be rational.

The obstruction is on input directions. It does not cover using the
scalar transcript of an implementation of the calls, recovering the
answer by other identities on $A$, or decoding products by general
nonlinear rules. The number of rounds in (2) is compatible with
near-linear work.

## The structure of a batch

Stack the directions as rows, with one column per site. In the proof
start with a free constant row $\mathbf1$. If $X_j$ denotes the column
so far at site $j$, its new column is
$$
                Y_j=\begin{pmatrix}X_j\\R_j z\end{pmatrix}.
$$
Here $z$ concatenates all the words of this batch on disjoint sets of
seats, using their union matching. For each single call the coefficient
rows for all sites and channels are a signed permutation of the rows
of the block diagonal matrix with blocks $K_j$. Consequently
$$
                    R_j R_i^\top = \mathbf1_{\{j=i\}}\,G              \tag{3}
$$
for one common $G$, with blocks $qI_q$ for the calls. Two distinct
sites can depend on the same edge, even through different channels.

Say an edge touches a site if either seat occurs with nonzero
coefficient there. For any site, the number of sites sharing a
touching edge with it, counting itself, is at most $g$. Indeed one
call has at most $q^2$ touching edges at the site and each edge touches
at most $2q$ sites. Sum over the batch. The proof uses only (3),
this bound, and integer columns of height at most $k$ with entries
bounded in magnitude by $k$.

## Reserving a set of columns

We will need the parity restriction even on rational forms taking
integral values **only on the chosen columns**. To do this, keep
enough actual columns to generate all remaining possibilities by
integer combinations.

Start a reserve with the zero lattice. As long as possible, pick an
available site at which *some* possible $Y_j$ is outside the lattice,
choose a transversal on the edges touching that site to realize this
column, and add the site to the reserve. Enlarge the lattice by its
column. Remove from availability this site and every site sharing any
of those edges. Thus all edges touching a still available site are
free. At the end the reserve columns generate a lattice containing
every possible column at every still available site.

There are at most $s$ selected columns. In the list of strict lattice
extensions, move to the front the $r\le k$ columns which increased
rational rank, retaining their order. All other extensions remain
strict. A column dependent over the rationals when selected cannot
use any later rank increase in an integer representation, by linear
independence modulo the earlier span. Project injectively on the
span onto $r$ coordinates with a nonsingular minor of these first $r$
columns. Their projected lattice has index the absolute determinant
in $\mathbb Z^r$, at most $(k\sqrt k)^r$ by the column norms. Each
remaining extension at least halves the index. This gives the bound,
including the empty list when $r=0$.

## Parity on the remaining blocks

Fix a partition into four-site blocks. After taking one or more
disjoint reserves as above, each time starting a new lattice and
retaining all removals, write $U$ for the available sites. Let $L$
be the integer span of **all possible** $Y_j$ for $j\in U$. It is
contained in the actual lattice of each reserve. All choices on
edges touching $U$ remain free.

Take any collection of whole blocks inside $U$ with the following
prior property. Every rational row $u$ with $uX_j$ integral on $U$
has even sum on each of these blocks. We claim that the free edges
can be settled so that simultaneously
$$
                   \sum_{j\in B}Y_j\ \in\ 2L
                  \qquad\text{for every such block }B.               \tag{4}
$$

Modulo $2L$ the list of these sums is affine over the binary field
in the endpoint and sign bits of each free edge. Switching endpoints
changes an individual column by an element of $L$. Reversing the
sign reverses that difference, so the mixed term vanishes modulo
$2L$. Different edges enter additively. This also handles an edge
touching several blocks.

If the affine image misses zero, some binary linear functional is
constantly one on it. Each block component of that functional lifts
to a rational row $(u_B,v_B)$ integral on $L$. Indeed take an integer
basis of the lattice, lift its prescribed bits to $0,1$ and solve for
the row on that rationally independent list. Thus for all legal
choices on the free edges,
$$
 \sum_B\sum_{j\in B}u_B X_j + Wz \ \in\ 1+2\mathbb Z,\qquad
        w_{B,j}=v_B R_j,\qquad W=\sum_B\sum_{j\in B}w_{B,j}.          \tag{5}
$$

Vary the sign and then the endpoint on an edge. The two coefficients
of $W$ are integers of the same parity, since the changes in (5)
are even. Both coefficients vanish on any already fixed edge.
Also, for **every** $j\in U$ and each $B$, the value
$u_B X_j+w_{B,j}z$ is integral for every choice. This time the changes
need only be integers. So the two coefficients of $w_{B,j}$ on each
edge belong to $\tfrac12\mathbb Z$ and have the same fractional part.

For $j\in B$, (3) now gives
$$
     \beta_B=v_B G v_B^\top
        =\langle w_{B,j}, W\rangle\ \in\ \mathbb Z .                  \tag{6}
$$
Indeed distinct sites are orthogonal, and on a pair of half-integers
the two equal parities of $W$ make the dot product integral. For any
$j\in U$ the same $\beta_B$ is the squared norm of $w_{B,j}$. Each
pair of nonintegral half-integers contributes $1/2$ modulo one to
that norm, hence the number of such pairs is even. Picking one signed
entry per pair gives an integer. It follows that $u_B X_j$ is integral
throughout $U$. The prior property makes the first sum of (5) even.

Finally $\|W\|^2=\sum_B 4\beta_B$ is divisible by four. On a matched
pair of integers of the same parity, the sum of the two squares
modulo four is twice the parity of either signed choice. Thus $Wz$
is even too, contradicting (5). This proves (4).

## Allowing later deletions

After batch $i$ maintain a list of exceptional blocks. After any
deletion of at most $D_i$ sites, every rational row taking integer
values on the surviving columns has even sum on each surviving
whole block outside this list. Initially there are no exceptions,
since the only row is $\mathbf1$. Set $D_b=e$ and work backwards by
$$
                 D_{i-1}+1=(1+gs)(D_i+1).                           \tag{7}
$$

At batch $i$ form $D_i+1$ reserves. The removed sites number at
most $gs(D_i+1)=D_{i-1}-D_i$. Add every block meeting those sites
to the exceptional list. The previous guarantee with this removal
as its deletion gives the prior property on $U$ for all blocks still
off the list. Enforce (4). After any deletion of at most $D_i$ sites,
one entire reserve survives, so a row integral on the survivors is
integral on $L$. Equation (4) proves the required even sums. Empty
reserves cause no problem since they can occur only when there is
nothing left to protect, due to the initial row of ones.

There are at most $D_0-D_b$ exceptional blocks at the end and the
last deletions spoil at most $e$ more. For a target odd on every
block, all $n/4$ blocks must be among these, giving (2).

To see why this also obstructs **ordinary row sums**, let $h$ be the
indicator of one site per block and $c=2h-\mathbf1$. Run the proof on
the columns with every returned direction multiplied sitewise by $c$,
leaving the auxiliary row $\mathbf1$ unchanged. This amounts to
replacing $R_j$ by $c_j R_j$ and preserves (3) and all edge incidences.
Return the actual words and their actual products on the original
requests. The proof permits any next batch. If the original directions
alone span $\mathbf1$ off $e$ sites, the transformed directions span
$c$ there. Adding the auxiliary row and halving gives $h$, already
excluded when (2) fails. For another full sign target $f$ multiply
by $c_j f_j$ instead. The auxiliary row is used only in the proof
of this full sign conclusion.

## Four sites and two channels

Take $K_j=W_2$, with the sum of the entries of packet $j$ going to
site $j$ in the first channel and the difference in packet $j+1$
going to site $j$ in the second, cyclically. Use no sign changes.
For the matching internal to packets take the positive first seat
except in packet one, where we take the positive second seat, numbering
from zero. The two directions are $(1,1,1,1)$ and $(-1,1,1,1)$, so
their half-difference isolates site zero. This particular reply shows
why checking just the parities of the original directions can fail.

Run [the small check](lattice.py) with
~~~sh
python3 -B artifacts/hs-pair/lattice.py
~~~
It prints `105 64 256`. For each of the 105 matchings it enumerates
the 256 signed transversals and checks (4) on one block, taking $L$
to be generated by all possible columns with first coordinate one.
In this example $2\mathbb Z^3\subseteq L$. Flipping one selected sign
changes a column by twice a single channel unit, since the channels
at one site use distinct packets. This gives both channel units
doubled, and doubling any column gives twice the first unit after
subtraction. Thus testing the half-sum in $L$ requires only the binary
span of the columns. Between 64 and 256 transversals per matching pass.
This checks the local choice in (4). The reserves are what make the
possible-column lattice usable against divisions on a full transcript.
