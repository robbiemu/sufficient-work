# Reconstructing a hidden binary Hadamard hierarchy by random fingerprints

For the binary hierarchy with arbitrary hidden column order, there is a
randomized algorithm that recovers the entire compact description from
scalar sign probes in near-linear time with high probability. This also
holds if the axis of each split is hidden and can change at every node.

Let d be a power of two. Start at order one with either sign. A member of
U_s at s=2a can after possible transposition and row and column signed
permutations be presented as

    (X_u,  Y_u),   (X_u, −Y_u)            for u=1,...,a,                (1)

where X,Y belong to U_a. Denote by V_s the same recursion with no
transpositions. This includes the family of tree.md after hiding all
column and row permutations. Both families are closed under signed
permutations. All members are sign Hadamards, by taking inner products
of the displayed rows. The input promises membership and supplies only
scalar entry access. There is no initial fingerprint or representation.

For 0<δ<1 use w=ceil(log₂(64d⁴/δ)). With probability at least 1−δ the
algorithm reconstructs an exact signed, permuted, and possibly transposed
recursive presentation. It charges O(d w⁴) scalar probes and O(d w⁶)
elementary word operations, including generating the needed independent
random bits. It can stop with failure, or give an incorrect description,
on the exceptional event. The time bound is unconditional, with an abort
on inconsistent data. The bound for counting operations on w-bit
objects may also be taken with polynomial extra factors in w. The main
regime has δ inverse polynomial in d.

For V_d apply the weighted recursion in compact.md to the recovered
description. This gives the shared mask, all transformed rows and a check
in O(md(1+log d)) additional exact-real operations. For U_d, reversing
all linear gates when a subtree is transposed gives a linear transform
circuit of size O(d(1+log d)). The construction in circuit.md then gives
the shared mask and direct checks with O(md polylog(4md)) additional
operations under its exact-real model. In either case the extra step
gives the H1 peak for the actual matrix on the event of correct recovery.
A check using a recovered presentation cannot on its own certify that
event. This is a randomized reconstruction result. For mask selection
alone uniform independent signs already give a constant success
probability without reading the matrix.

## Which split may be used

Write a row or column as projective when its global sign is ignored.
A row shift is a sign vector g on the columns, taken up to global sign,
such that multiplying each row coordinatewise by g permutes the
projective rows. A nonconstant row shift induces a fixed-point-free
involution on the rows. Each pair has product equal to g up to sign,
so the two signs in g occur equally often by row orthogonality.
Choose any representative row from each pair, restrict to each sign
half of g, and keep the same ordering in both halves. The two resulting
matrices are sign Hadamards. For two distinct representatives their
inner product vanishes, and their product weighted by g also sums to
zero by orthogonality with a partner. Taking sum and difference proves
orthogonality on each half. Keeping the pair order, the representative
and partner signs, and the column partition records (1).
A column shift means the corresponding operation after transposition.

Every nonconstant row shift in V_s splits it into members of V_{s/2}.
In U_s **any** nonconstant shift on **either** axis splits into members
of U_{s/2}. Here is a simultaneous induction. There is nothing to show
at order one. Put the given presentation into (1), transposing at the
start in the U case if necessary. This does not affect the claim because
changing signs and order only changes the corresponding representatives
and labels.

* For a row shift g equal up to sign to the displayed split the claim is
  immediate. Otherwise its restrictions to the X and Y columns induce
  row shifts of both children with the same permutation of u. This
  follows by restricting a shifted row to its two halves. Each half
  identifies its child row projectively. The permutation is nonidentity
  since if it were identity both restrictions would be constant. Thus
  it pairs distinct values u,u'. For each such pair use both original
  rows at u as representatives for the new split. Each sign half of g
  now has the form (1) with the corresponding restricted children
  supplied by induction.
* For a column shift h in U_s, the ratio of h on the two rows of each
  displayed pair must be constant over u. Indeed a column from X goes
  to a signed column either from X, whose pair ratios are all positive,
  or from the Y half, whose ratios are all negative. In the positive
  case h preserves both halves and corresponds to a common nonconstant
  column shift on X and Y, indexed by u. Apply induction in each child
  and choose representatives of its column pairs. In each sign half
  of h both rows at each retained u occur. The retained matrix has form
  (1) with these two smaller children. In the negative case h exchanges
  the halves. Choose all X columns as representatives. Each sign half
  of h contains one row from each displayed pair, giving X up to order.

A different choice of representatives in any of these arguments only
changes signs and order in the two smaller problems. This proves the
claim. In particular no search over alternative genuine splits is needed.

## A deterministic subroutine on sparse binary sets

Given a nonempty list S of distinct w-bit vectors, compute a basis of the
linear space K(S)={h:S+h=S} under binary addition. Also compute a vector
a(S) such that S+a(S) is a canonical representative of the translation
class. One implementation uses a binary trie with O(|S|(1+w)) nodes
and O(|S|(1+w)^4) elementary operations, allowing elementary binary
Gaussian elimination on O(w)-size systems at each node.

At length zero the only set is {0}. Recurse on nonempty suffix sets S_b
for each first bit b. With only one child normalize that child to start
at first bit zero, using the recursively supplied translation on the
rest. Its stabilizer has first bit zero and the child basis as tails.
With two children let a_i be their translations, C_i=S_i+a_i their
canonical suffix sets and K_i their stabilizers. The stabilizer with
leading bit zero has tails K_0 intersection K_1. There is a shift with
leading bit one exactly if C_0=C_1, and then (1,a_0+a_1) is one.
These data give a basis.

For normalization put the lexicographically smaller canonical child
first, relabelling the children for this calculation. Reduce a_0+a_1
to the same canonical remainder r modulo K_0+K_1 by binary elimination.
Solve a_0+a_1+r=k_0+k_1 with k_i in K_i. Use common suffix translation
a_0+k_0 after the chosen first-bit swap. This produces the ordered
suffix sets C_0 and C_1+r. Translating the input cannot affect the
unordered pair of canonical children or the coset of a_0+a_1 modulo
K_0+K_1, since the same tail was added to both children. Ties in the
child ordering therefore give the same representative as well. This
proves the induction. Canonical sets can be stored as sorted lists with
ordinary comparison sorting. Across one level there are |S| elements
and each comparison costs O(w). Since log₂|S|≤w this fits the bound.

## Projected rows and exact subgroup cuts

At a node of size s>1 consider the row axis. Read the anchor column and
normalize all rows so that their anchor sign is positive. Then negate
columns as needed to make a chosen reference row 0 all positive.
Call the normalized sign table B. A full reference row can be read at
cost s. Any subsequent request for B_ij uses at most one new raw probe.
A projective row shift now has a unique representative positive at the
anchor. It permutes the normalized rows without row signs.

Read w independent uniform columns with replacement. Let z_i be the
w-bit observed row of B, using one for a negative sign. If any coincide,
report failure. Distinct rows disagree on half the columns, so this
event has probability at most s² 2^(−w). The z_i are all distinct
hereafter and z_0=0.

Use the trie subroutine to find G=K({z_i}). This group has size at most
s since the orbit of 0 is contained in the list. For each g in G there
is a known permutation π_g defined by z_{π_g(i)}=z_i+g. A lookup uses
O(w) time in a trie. All real row shifts inject into G because their
observed vectors are the labels of their images of row 0. A g in G
is genuine exactly when

    B_{π_g(i),j} = B_{i,j} B_{π_g(0),j}            for all i,j.       (2)

In that case the last multiplier is its full sign vector on columns.

For each generator of a basis of G test (2) on sw fresh independent
uniform cells. A failure of (2) anywhere means the two sign Hadamards
on either side are different, hence differ on at least s cells. Indeed
for two such matrices D,E put M=(D−E)/2. Then M=−D Mᵀ E/s, so every
entry has absolute value at most |supp M|/s. A nonzero entry has
absolute value one. Thus a false generator passes the entire test
with probability at most (1−1/s)^(sw)≤2^(−w). The same estimate
holds conditional on every earlier probe and choice for a fixed input.

Given a witnessed failure (i,j) for g, enumerate the current G and
evaluate

    f(h) = B_{π_h(i),j} B_{π_h(0),j}                  for h in G.

Each genuine shift k still in G is a period of f because the two
factors both gain the same multiplier under k. But f(0)≠f(g).
In coordinates on a basis of G, apply the sparse binary subroutine to
the nonempty set where f=+1. Its stabilizer is exactly the periods of f.
Replace G by this proper subspace. This costs at most 2s extra probes
and O(s w⁴) operations. All genuine shifts remain and the size drops
by at least a factor of two. Restart the generator tests in this new
subspace, using fresh samples.

If there is no witnessed failure in a full pass, return the subgroup.
On the event of no false pass, it is precisely the group of genuine
shifts since genuine shifts form a subgroup. If nontrivial, take its
first basis element in a fixed order. The associated row matching is
π_g and the partition is given by row π_g(0) of B. Read that row in
full. Return the pairing and partition in the original coordinates,
including the row signs obtained from the anchor. The child matrices
are just restrictions of the original table, using paired
representatives, so no extra probes are needed to prepare their
oracles.

## Cost over the hierarchy

For V use only the row axis. For U try the column axis if the row axis
returns a trivial group. On correct preceding choices, (1) guarantees
at least one nontrivial shift, and the closure argument ensures that
recursion remains valid. At order one read the sign. Use fixed choices
for orientation, ordering and representatives. Abort on any detected
inconsistency such as an unbalanced partition or no available shift.
Even in case of an undetected error, use only balanced splits, so the
same tree size bound always holds.

Per orientation the dimension of G is at most log₂ s. At most
1+log₂ s rounds test at most log₂ s generators apiece. With at most
s w probes up to a constant factor per generator, this uses O(s w³)
probes and O(s w⁵) operations including subgroup refinements. Generating
the addresses uses O(log s) bits each, or O(w) operations. All accesses
to original rows and columns can be routed using index lists prepared
in linear time per node. The sums of node sizes per level are d and
the number of levels is at most 1+log₂ d, giving the claimed costs.

For the error bound consider the first bad event along any execution.
There are fewer than 2d nodes, at most two axes at each, at most
d² 2^(−w) conditional probability of a collision at each projection,
and at most d² generator tests per axis for d≥2. The union bound gives
at most 8d³ 2^(−w)≤δ. The statement at d=1 is exact.

## Where deterministic recovery would have to go further

For Walsh W[t,y]=(−1)^(t·y) on k bits, any subspace L and any affine
cosets R=x+L and C=y+L^⊥, negate the rectangle R times C. This stays
in V_d. To see it choose dual bases so that L consists of the last
l bits, where l is its dimension. The column coset C fixes the last
l column bits. Use Walsh on these last bits as outer factor. At that
one value of the outer column, the inner Walsh on the first k−l
bits has one row sign changed, precisely the first bits of x. This
is in V_d by splitting the outer factor bit by bit. Either endpoint
dimension just changes one row or column sign.

A deterministic exact learner with O(d polylog d) charged time run on
unchanged Walsh must probe a point of every such rectangle. Otherwise
the unchanged replies also describe the switched completion. Running
that learner against a Walsh formula would construct a uniform list
hitting all these paired affine flats in O(d polylog d) time. This is
a necessary condition for exact learning. It does not impose the same
condition on mask selection alone.

For an order-16 example, take R to have the first two bits fixed
to one and C the last two bits fixed to one. The anchor and the four
Walsh basis columns are untouched. These four columns distinguish
all rows, yet the projected group of all four-bit shifts contains
false generators. For g=e₁, i=e₂ and j=e₃+e₄, equation (2) fails
on the switched matrix. In fact f(h)=(−1)^(h₁), so this one witness
eliminates every shift with first bit one. Exchanging the first two
coordinates gives the second cut. The remaining shifts on the last
two bits are genuine.

Run `python3 -B fingerprint_check.py` here. It tests 2,040 translations, the two generator cuts, and 28 randomized hidden hierarchies with both axis choices. The [hidden-child](hidden.md) example with its column order shuffled and a switched Walsh example at order 256 each reconstructed all 65,536 entries. Seed 22 misses the switched rectangle in the initial projection and still needs two subgroup cuts. Counting repeats, these cases used 1,001,472 and 1,161,786 reads respectively. The asymptotic recovery bound is not a small-order saving.
