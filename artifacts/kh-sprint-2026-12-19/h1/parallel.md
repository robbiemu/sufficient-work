# Deterministic learning with a large group of row or column translations

Let A be a d by d sign Hadamard, H=A/√d, and k=max(1,ceil(log₂ d)).
Represent signs as bits with a negative sign encoded by one. Dephase
by replacing each bit a_ij by a_ij+a_i0+a_0j+a_00 over the binary field.
This costs two full anchors and constant work per subsequent sign read.
The first row and column become zero. Denote the dephased matrix by B
and its set of d distinct row vectors by S. For a binary vector g define

    D(S) = {g : S+g=S},         b(S) = d / |D(S)|.

D(S) is a linear space. It acts freely on S by translation, so b(S) is
the number of its orbits. Equivalently b(S)≤L means S is the union of at
most L cosets of a single subspace. Indeed such a subspace must be
contained in D(S), and the converse uses D(S) itself. Changing the anchor
column from 0 to j acts on dephased rows by the injective linear map
v ↦ v+v_j 1 from the old anchor hyperplane. Changing the anchor row
translates the row set. Thus b is invariant under signed permutations.
The analogous parameter for the columns is b(S') for the rows S' of Bᵀ.

## Claim and representation

Given only raw scalar access, d, and a bound 1≤L≤d, suppose

    min(b(S),b(S')) ≤ L.

There is a deterministic algorithm, without knowing the axis, that
recovers a compact description using O(d k⁴ L²) sign probes and
O(d (1+k+L)^8) elementary word operations including setup. It selects
one sign mask for any fixed bank of m≥1 real rows x_i, returns all
transforms and checks the peaks in O(md(1+k+L)) further exact-real
and word operations. It guarantees

    ‖H diag(s) x_i‖∞ ≤ ‖x_i‖₂ √(2 log(2md)/d).

The real model uses arithmetic, comparisons, cosh or exp, and log and
square root for setup. Addresses are ordinary O(log(2md))-bit words.
The large exponent in the setup bound is only an upper bound. For any
given polylogarithmic L these are near-linear raw-table bounds. No
tree or affine coordinates are supplied, and d need not be a power
of two. A promised upper bound matters for certifying that the probes
suffice. The result is not a test of membership on arbitrary inputs.

The representation found is, after permutations and signs, either

    A_{(u,h),(c,j)} = (−1)^(h·c) X_c(u,j)                           (1)

or its transpose. Here h,c are binary vectors of length r with t=2^r,
d=bt, b≤L, and the X_c are arbitrary sign Hadamards of order b.
All axes, orbit labels, signs and child matrices are recovered.

## Separating labels by resolving collisions

First try the row axis. The proof for this attempt assumes b(S)≤L.
It will also give caps and rejection rules when that assumption fails.
Write D=D(S) and b=b(S). Since S contains zero, its linear span has
dimension at most

    log₂ |D| + b−1 ≤ k + L−1.

One can use a basis of D and one offset per nonzero coset. Start with
empty labels on rows. While two rows still have identical labels, read
both in full and choose the first column on which they differ. Read
that column on every row and append the resulting bit to every label.
This column increases the binary column rank since all previous
columns agree on the selected pair. Thus after at most k+L−1 iterations
all labels are distinct. A trie finds a collision deterministically.
Denote the resulting w-bit labels by z_i and their set by Z. In
particular z_0=0. No separation on the whole linear span is needed.

Compute the group G=D(Z) using the binary trie subroutine in
[fingerprint.md](fingerprint.md#a-deterministic-subroutine-on-sparse-binary-sets).
That subroutine canonically translates the two child suffix sets,
intersects their stabilizers, and includes a first-bit swap exactly
when their canonical sets agree. It costs O(d(1+w)^4) operations.
For g in G let π_g be given by z_{π_g(i)}=z_i+g, using trie lookups.
The coordinate projection maps D injectively to a subgroup K of G
since every element of D is itself a row and the row labels are
distinct. Hence

    |G|≤d,     dim G≤k,     [G:K]=b/a,     a=d/|G|.

Here a counts the orbits of G. A projected g is genuine, meaning
g in K, exactly when

    B_{π_g(i),j} + B_{i,j} = B_{π_g(0),j}             for every i,j.   (2)

The reverse implication follows because row π_g(0) then translates
every actual row to another actual row, and its observed label is g.

## A deterministic list meeting every relevant coset

Keep the initially computed G fixed in the next construction. Within
each of its a orbits, rows can be indexed by the elements of G, using
any fixed origin. Put ℓ=floor(L/a), so [G:K]≤ℓ. Choose a binary basis
of G and write p=dim G. We construct a list of O(k²ℓ²) elements meeting
every coset of every subgroup of index at most ℓ in G.

For p=0 use zero. Otherwise take a binary field of order q equal to
the least power of two at least 2kℓ. Use any nonzero binary linear
functional τ on the field. For every x,y in the field list the p bits

    v(x,y)_j = τ(y x^j),                    j=0,...,p−1.

For any nonzero binary linear form α, its evaluation on the list is
τ(y P(x)) for a nonzero polynomial P of degree at most p−1. The
average of (−1) raised to this value is the fraction of roots of P,
at most (p−1)/q < 1/(2ℓ), since each nonzero P(x) makes the bit
balanced over y. The indicator of a coset of index h is the average
of the h binary characters on the quotient with signs chosen for its
offset. This follows by cancellation of nonconstant characters. Its
mean on the list is therefore at least (1−(h−1)/(2ℓ))/h>0 for h≤ℓ.
This proves simultaneous coverage, without choosing addresses based
on the unknown subgroup.

For completeness one can find a degree-m irreducible for q=2^m by
enumerating monic binary polynomials and trial dividing by all monic
polynomials of degrees 1 through floor(m/2). This takes at most
O(q² poly(m)) elementary operations using ordinary polynomial division.
Existence also follows by taking the roots of x^q−x in a splitting
field. There are q distinct roots, closed under the field operations.
The degree of each element over the binary field divides m. Those
of smaller degree are contained in the union of the roots of
x^(2^i)−x over 1≤i≤floor(m/2), fewer than q roots in total.
Thus some element has degree m. These choices and all field arithmetic
are charged.

Translate the list from one origin in each G-orbit to get a set R of
physical rows. It meets every true K-orbit and has size at most

    O(a k² ℓ²) = O(k² L²/a).

The list remains valid through all subsequent subgroup refinements
because it was built for every allowable subgroup of the initial G.

## Exact subgroup recovery

For every candidate g in G and every column j the left side of (2)
is constant along each K-orbit. Indeed π_g commutes with every π_h
for h in K, and both summands gain the same bit under h. It follows
that checking (2) on just the rows in R and all columns is exact.
For a test read those rows, their π_g images and the reference image.
This uses O(d(1+|R|)) scalar probes.

Maintain a current subspace F initially G. Test the generators of
a basis of F. After a witnessed failure at (i,j) for g, form the
one-column function on F

    f(x) = B_{π_x(i),j} + B_{π_x(0),j}.

Every h in K is a period of f, but f(0)≠f(g). Replace F by the
stabilizer of the nonempty set where f is zero or, if desired, where
it is one. Both sets are nonempty and have the same stabilizer.
The binary trie subroutine in coordinates of F does this in
O(d(1+k)^4) operations after at most 2d new sign probes. Restart
the basis tests on this smaller space. There are at most k strict
dimension drops. If a full basis passes, F=K. The argument keeps all
genuine translations and uses only O(k²) generator tests in total.
This is the subgroup refinement of fingerprint.md with deterministic
witnesses.

## Recovering the factors

Write r=dim K, t=2^r and enumerate the b=d/t orbits, choosing one
representative for each as u. Index the rows of that orbit by h in
the coordinates of a fixed basis of K. Read the b representative rows
and the images of row 0 under the r basis shifts, all in full.
For each column y let c(y) be the r bits in the latter rows at y.
Repeated use of (2) gives

    B_{(u,h),y} = B_{(u,0),y} + h·c(y).

Thus all columns sharing c have sign vectors on the b representatives
which are pairwise orthogonal. Indeed the full inner product of two
such columns is t times their inner product on the representatives.
Each c therefore accounts for at most b columns, and as d=bt there
are exactly b for every c. Order each group by physical index to
obtain the matrices X_c in (1), using the representative entries.
They are sign Hadamards. The two initial anchor lists undo dephasing.

## Unknown axis

Make the same attempt on Bᵀ. Cap both attempts by rejecting an attempt
if the collision limit is exceeded, if a>L, if a current subgroup
has index d/|F|>L in the sense of orbit count, or if the proposed
description lacks b columns in some group. One may also check the
small X_c directly in O(t b³) operations. These caps never reject a
promised axis. All candidate formulas that remain have the stated
form, but a false promise for an axis could produce an incorrect
table. At least one candidate is correct.

If only one remains, use it. If both remain, use each row orbit of the
row candidate to mark its origin and the rows labelled by basis vectors.
Mark analogous columns from the column candidate. Read all entries in
these marked rows and columns and reject any candidate disagreeing
anywhere on their union. This uses O(dL(1+k)) extra probes. At least
one candidate survives. If both survive, the two descriptions agree
everywhere, by the following argument on each rectangle formed from
a row orbit and a column orbit.

Use h for the row-orbit coordinate and z for the column-orbit
coordinate. In bits the first candidate has form α(z)+h·p(z) and the
second β(h)+z·q(h). Their values agree for every h at z=0 and at
all basis vectors z. For any z use affine interpolation in z on the
second formula. The resulting function of h is affine since all the
interpolated slices in the first formula are affine in h. Thus both
formulas at this z are affine in h. They agree at h=0 and all basis
vectors h by the other marked slices, which proves equality there
for every h. Zero-dimensional orbit coordinates are permitted.

The collision search and all initial labels cost O(d(k+L)) probes.
The O(k²) basis tests account for O(d k⁴ L²) probes, including rereads.
All orbit tables, group cuts, lookups, field operations, dephasing and
the two-candidate check fit O(d(1+k+L)^8) elementary operations.
For example w≤k+L, initial stabilization costs O(d(1+w)^4), each of
at most k further stabilizations costs O(d(1+k)^4), and a generator
test can use O((1+w)^2) bit operations per sampled row to address its
partner and constant work per sign. The field has q≤4kL elements and
can use schoolbook arithmetic on O(log(2kL))-bit coefficients. Even
trial division for field construction and the small child checks fit.
This concludes the raw access and preparation argument.

## Selecting the signs in both orientations

Use unnormalized sign transforms and the weighted cosh guarantee of
[compact.md](compact.md). For a bank of inputs v_i, arbitrary
nonnegative output weights W_ip and λ>0 the desired comparison for
a transform M is

    Σ_{i,p} W_ip cosh(λ (M diag(s)v_i)_p)
    ≤ Σ_{i,p} W_ip ∏_j cosh(λ v_ij).                                (3)

For a dense sign transform of order b, fix one input sign at a time
using partial output sums and products of coshes of the still
unprocessed coordinates. At each step the two choices average to
the previous cost, by the cosh addition formula. Choose the smaller,
positive on ties. This proves (3) in O(mb²) operations. The proof
also works with a different sign transform for each bank row,
retaining one common mask. For Walsh of order t, recursive
order-two weighted composition gives (3) in O(mt(1+log t)).
Both algorithms return the actual transforms.

In (1) use the weighted composition directly, with dense selectors
for X_c and the Walsh selector for the outer transform. For clarity
the other orientation uses a slightly different last step. With
input coordinates (u,h) and outputs (c,j), first process each u
by Walsh on h, calling the signed outputs y_{icu}. Let

    D_{iu} = ∏_h cosh(λ v_{iuh}).

When processing u use Walsh output weights

    (Σ_j W_{icj}) ∏_{p<u} cosh(λ y_{icp}) ∏_{p>u} D_{ip}.

By (3) each replacement of the factor D_{iu} by cosh(λ y_{icu})
does not increase the summed cost. Now apply the dense argument to
the bank indexed by (i,c) on the b inputs y_{icu}. Its sign matrix
is X_cᵀ and its output weights are W_{icj}. The resulting b signs
are shared over all (i,c), so one may multiply the entire input
block for each u by its assigned sign. The resulting actual
transforms are those of the transpose, and the final cost obeys
(3). Prefix and suffix products take O(md) work. Either orientation
therefore costs O(md(1+k+b)), including reading the description.
Permutations and signs are restored as in compact.md.

At the top normalize each nonzero bank row to Euclidean norm one,
leave zero rows zero, take all weights one and λ=√(2 log(2md)).
The right side of (3) is at most md exp(λ²/2) by cosh(v)≤exp(v²/2).
A peak exceeding λ would contribute more than exp(λ²)/2, equal to
that upper bound. Rescale row norms and divide by √d. A final direct
cell check takes O(md) additional operations.

## Relation to hidden affine pieces

The [hidden affine theorem](structured.md) allows an unknown union of
a fixed q disjoint affine pieces with possibly different directions.
Here parallel pieces suffice and their number L may grow as an
arbitrary fixed power of log d. Neither condition contains the other,
even if either axis is allowed.

For one direction take t=2^h, b the least power of two at least h²,
and h sufficiently large that t≥2(b−2). In (1) use Walsh of order b
with row permutations P_c fixing zero, so the dephased bits are

    h'·c + P_c(u)·j,

where h' has h bits. The row index parameter is at most b, by the
translations of h'. The binary rank is at least h+b−2. To see this,
the j=0 columns span the h linear functions of h'. Subtracting that
column from the j=e₁ column gives the first bit of P_c(u), which
may be any indicator of b/2 nonzero values of u. Enumerate the
nonzero values as 1,...,b−1. For each i=1,...,b−2 choose two
such subsets differing by replacing i with b−1, using fresh c
values for both. Their difference spans the vector supported on
{i,b−1}. These b−2 independent functions vanish at u=0 and are
independent of the h earlier ones. A union of q affine pieces in a
d-point set has rank at most q(1+log₂ d), since each piece spans
at most one dimension more than its affine dimension. The rank of
the transpose is the same. Thus no fixed q covers this family.

For the reverse direction use the two-block family of structured.md.
Let h≥6 and take a permutation P of the h-bit space fixing zero and
all basis vectors and swapping one disjoint pair x_i,x_i+e_i for each
i. Such pairs can be chosen greedily. At step i the 2^(h−1) disjoint
candidate pairs in direction e_i have at most h+1+2(i−1) forbidden
points. Take bits

    e c + P_c(u)·j,     c,e bits,     P_0=identity,    P_1=P.

The columns form two disjoint affine flats. Their directions intersect
only in zero. Indeed if a·u=b·P(u) for every u, the basis vectors give
a=b and the swapped pairs give b_i=0 for all i. A column translation
preserving each of the two halves must belong to this intersection.
One exchanging the halves would require equal directions. A
translation either preserves both halves or swaps them because the
coefficient of e in every column is c. The column group is trivial.

For a row translation, restriction to the c=0 half forces a fixed
shift u↦u+v. On the other half P(u+v)+P(u) must be constant. There
are two points u,u+v both fixed by P since at most 4h<2^h choices
of u are excluded. Hence the constant is v. The displacement map
P(u)+u is therefore invariant under v. Its nonzero fibers are
exactly the designated pairs, so v belongs to every {0,e_i} and
v=0. The row translations are precisely the two shifts of e.
Thus both index parameters are at least d/2 despite the two-flat
description. In particular a fixed number of unrelated directions
does not imply a low-index group.

## Checks

Run `python3 -B parallel_check.py` and `python3 -B parallel_cross.py` in this directory. The first checks coset coverage on 522,753 pairs of binary equations, 15 reconstructions including order 24, both axis choices, 72 exact weighted transpose outputs, a rank-69 restriction at order 8,192 and a two-flat example with group orders two and one. The setup bounds use deterministic tries. The replay uses sets for convenience and compares all entries separately on the small examples.

The [second check](parallel_cross.py) shows why both candidates need validation. At order 16,384 take the usual Walsh bits plus the indicator of `i mod 4 = 3` and `floor(j/4) = 10` jointly. This is (1) with a sign change of inner row three at outer column ten. With L=4 both initial separation runs give ordinary Walsh coordinates. The secondary axis has 14,780 physical columns touched by the generator checks, all missing columns 40–43. Thus Walsh can pass on that axis. A marked row in the true orientation rejects it at entry (3,40). The test examines the probe sets and relevant slices, without scanning the full order-16,384 table.
