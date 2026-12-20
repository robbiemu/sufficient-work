# Short random seeds and a deterministic learner under a row shuffle

This strengthens fingerprint.md. The two statements below have the same
input family U_d (or V_d), scalar access and recovery guarantee as there.

1. For every fixed table, the randomized reconstruction can use only
   O(log(2d) log(2d/δ)) independent fair bits in total with failure
   probability at most δ.
2. Fix any table and apply just a uniform random permutation to its rows.
   There is a deterministic algorithm whose failure probability over this
   permutation is at most δ. Arbitrary column order and signs can be
   fixed before the shuffle. No other random choices are needed. The
   resulting description includes the actual physical row order.

In each case set k=log₂ d, w=ceil(log₂(128d⁴/δ)). The O(d w⁴) probe and
O(d w⁶) operation bounds of fingerprint.md still suffice. Logs needed
for integer thresholds can instead be implemented by repeated doubling
and comparisons. The probability statement in the second part is not
a guarantee on every order of the rows.

## Making the recursive tree independent of projection choices

If the tested group is genuine, choose the shift whose permutation sends
physical row 0 of that node to the least possible nonzero physical row
index. Find it by enumerating the group, of size at most the node size.
Use a fixed choice of axes, with rows first, and use fixed rules for
representatives and ordering. The sign halves are oriented by the
anchor. This specifies an ideal tree of restrictions for every fixed
input. Its choices are defined from the *full* groups of genuine shifts,
independently of random projections and tests. The proof of closure in
fingerprint.md ensures all nodes in this ideal tree belong to the
promised family. The algorithm only needs to follow that tree on the
event that its tests recover all the groups correctly.

Generate w independent uniformly random strings of k bits, and use their
first a bits as the w projection columns at every node of size s=2^a on
either axis. The ideal nodes are fixed, so an ordinary union bound
controls projection collisions at all of them. Condition on the entire
projection seed and suppose there are no such collisions. At each ideal
node and orientation, the list of at most s candidate shifts in its
projected group is now fixed too. It suffices to hit a failure of (2)
for **each** false shift in this list. Every intermediate subgroup is
contained in that initial group.

## Reusing pairwise independent tests

Use w fresh independent test seeds of 5k bits each, independent of the
projection seed. For a given size s=2^a>1, in each trial generate a
uniform 2a by a binary Toeplitz matrix T by choosing its 3a−1 diagonals
independently. Also generate an independent uniform 2a-bit vector b.
Use prefixes of the 5k-bit seed partitioned in a fixed order for that
size. Test all s cells whose row and column labels are the two halves
of

    T x + b                 for x running over all a-bit vectors.

For fixed nonzero v the vector T v is uniform. Indeed write the entry
of T at (i,j) as t_{i−j} and take the least j₀ with v_{j₀}=1. Each
successive output in increasing i introduces a fresh independent
t_{i−j₀}, all other terms having smaller indices. Consequently for
distinct x,x' the two labels T x+b and T x'+b are independent uniform
labels. Their difference is uniform and the first label is uniform
independently of the difference by b.

For any fixed false shift the failure set in (2) has at least s cells.
The number Z of hits in a trial, including repetitions, therefore has
mean μ≥1 and variance at most μ by pairwise independence. Cauchy gives

    Pr[Z>0] ≥ (E Z)² / E[Z²] ≥ μ/(1+μ) ≥ 1/2.

Independent trials reduce the miss probability to at most 2^(−w).
Reuse this same list at every generator test and every subgroup
refinement at that size on both axes. For fixed projection seed there
are fewer than 2d ideal nodes, at most two orientations each, and at
most d candidate shifts each. With no conditioning needed between
these events, the chance of missing any required failure is at most
4d² 2^(−w). The collision bound from the projection seed is at most
4d³ 2^(−w). Together these are at most δ/2. With none of these bad
events, every tested generator in every chosen subgroup is classified
correctly and hence the actual tree is the ideal tree.

Only 6kw independent bits were used. The lists can be prepared once
per size, in O(Σ_s s w k²)=O(d w³) elementary operations using direct
binary matrix multiplication, and reused. The other work is unchanged.

## Extracting the seed from shuffled rows

When d≤128w², use a full deterministic reconstruction. For each possible
axis and each possible image of the normalized reference row, test all
rows using full-length binary labels and a trie. Each axis costs O(s³)
operations on a node of size s and the full algorithm O(d³), which is
O(d w⁴) in this range. Read the d² entries just once. The case d=1 is
immediate.

Otherwise read the first two physical columns. Their rowwise products
are balanced because the columns are orthogonal. Encode these products
as a binary string R of length d and stably group the rows according to
its bits. Let B be the resulting ordered table. For the fixed original
table, a uniform permutation is equivalent to choosing independently a
uniform order within each product class and a uniform balanced
interleaving of the two classes. Consequently R is a uniform balanced
string independent of B. The actual permutation between B and the
physical input is stored explicitly, so the sorted oracle uses one
probe per entry and its description can be returned to physical order.

Read disjoint adjacent pairs of R and keep the first bit of each
unequal pair. Conditional on the positions of unequal pairs and the
bits of equal pairs, the retained bits are independent and uniform,
because either order of an unequal pair preserves balance. Thus, if
there are at least 6kw unequal pairs, the first 6kw retained bits are
uniform independently of B, even after conditioning on having enough.

To bound the exceptional probability, first use independent fair bits
without conditioning on balance. The number M of unequal pairs has
E[2^(−M)]=(3/4)^(d/2). By Markov's inequality,

    Pr[M<d/8] ≤ 2^(d/8)(3/4)^(d/2) ≤ exp(−d/32).

Conditioning on balance multiplies this upper bound by at most d+1
since the central binomial probability is maximal among d+1 weights.
For d>128 w² we have 6kw≤d/8 and (d+1)exp(−d/32)≤δ/2. For the last
bound, log(d+1)≤w and log(2/δ)≤w, whereas d/32>4w². Report failure
if too few bits are obtained. Otherwise apply the short-seed algorithm
to B and undo the stable row grouping. The sum of failure probabilities
is at most δ.

For a prescribed row order the interleaving can be arbitrary. For
example, placing all positive products before all negative products
gives no unequal adjacent pairs when d is divisible by four. Deterministic
success over random row order gives no worst-case derandomization.

Run `python3 -B fingerprint_seed_check.py` here. This checks 35 pair distributions, 40,320 stable interleavings, 924 balanced inputs and candidate classification across 359 nodes including a projected collision with seed 42. It treats seed extraction and subgroup classification separately. It does not run the asymptotic shuffle learner end to end.
