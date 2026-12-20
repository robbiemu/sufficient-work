# Nearby sign Hadamards with hidden rank-one blocks

This extends the hidden binary tree argument to the full composition rule of compact.md and allows independent outer factors as well. Both the block structure and all factor descriptions may be hidden. The model for H1 is deterministic adaptive scalar access to the unknown sign table. Computation between probes is unrestricted.

## Promise and bound

Fix a leaf bound L≥2. A table of order s≤L may be any labelled sign Hadamard. At s>L require a decomposition s=RC with R,C≥2. After unknown permutations its rows are indexed by (a,b) with 1≤a≤R and 1≤b≤C, its columns by (c,j) with 1≤c≤C and 1≤j≤R. Write

    B[(a,b),(c,j)] = F_a[b,c] G_c[a,j].                               (1)

All R factors F_a of order C and all C factors G_c of order R must belong to the same recursive class. They may have different decompositions. The resulting B is Hadamard. Two columns in different groups are orthogonal by summing over b separately at each a. Within a group the assertion follows from G_c. Conversely, if a Hadamard has such a grid of rank-one sign blocks, factoring each block as an outer product of signs gives (1) with Hadamard factors. This follows from row orthogonality within each a group and column orthogonality within each c group. Membership of the factors in the recursive class is a further condition.

The class is closed under transposition and signed permutations of either axis, by induction. In (1) swapping the roles of row and column groups transposes the factors. Row signs are absorbed in rows of F_a, column signs in columns of G_c. Taking all F_a equal includes the composition in compact.md, including hidden decorations, and C=2 gives the binary column split.

For any sign center Z of order d, any r>0, and the nonempty subset of this class lying within rd entry flips of Z,

    log₂ |{B : dist(B,Z) ≤ rd}| ≤ O(L r log²(2d)).                     (2)

The implicit constant is absolute. A known promise of this class has deterministic adaptive identification using O(L d log³(2d)) scalar probes, including setup. A polylogarithmic leaf bound therefore suffices for near-linear probes on the entire recursively decomposable family, without providing even the root split. The proof permits exhaustive enumeration. It gives no near-linear time guarantee, no fast way of testing this promise, and no assertion that arbitrary Hadamards admit such decompositions with small leaves.

## Stopping

At order s write D=dist(B,Z), ρ=D/s. Call a node active when ρ≥1/2. An inactive node can be decoded just from its given center, since distinct sign Hadamards of order s differ in at least s positions. Indeed E=(B−B')/2 satisfies E=−B Eᵀ B'/s, so an entry of magnitude one implies |supp E|≥s. A stopped decoder uses the unique sign Hadamard at distance strictly less than s/2, without assuming that Z is itself orthogonal.

A single root bit indicates activity. At a nonleaf active node the encoder will send a list of *only the active children*. Absent children are stopped. At an active leaf list the differing entries from Z. For s≥2 this costs O(D log₂ s)=O(Lρ log₂² s) bits, including delimiters. Order one at the root can be handled directly.

## Recovering both partitions from the center

By transposing if needed assume R≥C. Write h=log₂ s, g=log₂ R and k=log₂ C, so h=g+k and g≥k≥1. Send the orientation and dimensions. The partitions can be sent in O(ρhk) bits as follows.

1. Choose a uniform a and t=2⌈k⌉+4 independent uniform b indices with replacement within that same row group. On these rows, columns belonging to one c have a common signature up to sign. Any two different groups have equal signatures up to sign with probability 2·2^(−t), by orthogonality of the columns of F_a. With probability at least 3/4 all C groups are separated. Since every sampled physical row is marginally uniform, the expected number of sampled entry errors against Z, with multiplicities, is tρ. There exists a list separating all groups with at most 4tρ sampled errors, by Markov's inequality and a union bound. Send the t physical row indices and list all sampled error positions. This costs O(ρhk) bits since ρ≥1/2. The decoder now knows the partition into c groups by grouping the corrected signatures up to sign.
2. Some c group contains at most D/C=ρR errors. Send its index. Mark rows with at least R/8 errors on those R columns. Send the indices of the at most 8ρ marked rows. On unmarked rows the relation of projective Hamming distance strictly less than R/4 on the chosen columns of Z recovers equality of the a group. Indeed the corresponding true rows on those columns are identical up to sign within one group and at distance R/2 even up to sign between groups, by G_c. Perturbing the two rows changes this distance by less than R/4. For each marked row name an unmarked representative of its group if one exists. For a wholly marked group name its least physical row for every member. This specifies the entire a partition in O(ρh) bits.

Use increasing least physical indices to order groups and increasing physical indices within groups on both axes. Such reindexing merely permutes rows and columns of the relevant factors. All lists can use a continuation bit per entry and a terminating bit. The width parameter is known and all indices used here have O(h) bits. The asymmetry between the two steps matters for unbalanced splits. Sampling independently on both axes would cost O(ρh²) also when k is constant.

## Extracting child centers

Inside each rank-one block the two sign factors can be simultaneously negated. Use a pair of anchors b₀,j₀ common to all blocks, sent in O(h) bits. Define the child extraction for any sign table M in the reconstructed order by

    V_c(M)[a,j] = M[(a,b₀),(c,j)],
    U_a(M)[b,c] = M[(a,b),(c,j₀)] M[(a,b₀),(c,j₀)].

For M=B, V_c(B) is G_c with row signs, and U_a(B) is F_a with column signs. The two sign choices cancel in their product, giving exactly B via (1). Use V_c(Z) and U_a(Z) as the child centers. The decoder thus has every child center before seeing any child data.

Consider independent uniform b₀ and j₀. For each child let ρ_child be its distance from its center divided by its order. Then

    E Σ_c ρ_{V_c} = ρ,                   E Σ_a ρ_{U_a} ≤ 2ρ.             (3)

The first identity counts a 1/C fraction of the D errors in expectation, divided by R. In U, a discrepancy requires at least one of the two factors to be wrong. For the first factor the expected number of errors is D/R, by uniform j₀. For the second, a wrong anchor cell is counted C times in the block. Its expected total count is C D/(RC)=D/R. Dividing by C proves the claim. No independence across blocks is needed, and no distinct anchors per block are sent.

## Amortizing the child list

We show inductively that every active node of width s≥2 has a description of length at most A Lρ h², for a sufficiently large absolute A. This excludes the activity flag paid by its parent. The leaf case was proved above. At an internal node the local information apart from active-child indices costs at most cρhk bits for some absolute c, including the final list terminator. Each active child index and its continuation bit cost at most c' h bits since C+R≤s. There are at most 2 Σ_child ρ_child active children. The child descriptions and indices together have expected cost at most

    A L ρ (g²+2k²) + 6c' hρ

by (3) and induction. Some choice of anchors attains at most this bound, and the encoder need only send the chosen pair. The slack is

    h² − g² − 2k² = 2gk − k² ≥ hk/2.

Thus A Lρ h² pays all costs for A sufficiently large, since k≥1. Sending a separate flag even for every stopped child could instead cost R+C bits when ρ is small.

If r<1/2 the root ball contains at most one candidate. Otherwise the root activity flag and the preceding bound give (2) by unique decodability from Z.

## Probe consequence and boundary

At any node of the identification tree, take the uniform distribution on the n≥2 surviving candidates. Let u be the largest minority probability in one cell. The majority center has expected distance at most ud² from a candidate, so at least half the candidates are in a 2ud²-ball. Two independent candidates differ on average in at least d/2 positions by minimum distance and at most 2ud², hence u≥1/(4d). By (2),

    log₂ n ≤ 1 + O(L u d log²(2d)) = O(L u d log²(2d)).

Read a cell attaining u. Either reply decreases log₂ n by at least −log₂(1−u)≥u. Starting with log₂ n≤d² gives O(L d log³(2d)) probes to reach a singleton. With known values off a set of Kd cells, the same argument at those cells replaces d by K outside the logarithms. Enumeration and cell selection need no unknown entries beyond these reads. Exhaustive sign selection after identification meets H1’s peak inequality by the random-sign union bound, but its computation is uncharged.

The binary product-matching shortcut need not find a split even at the top of this class. For a concrete test take R=C=8 with independent signed and permuted Walsh factors of order eight, as in the replay. To test a binary split on rows one only needs the products of row zero with the other rows. Any valid common product up to sign must be one of these, and multiplication by it must permute all rows up to sign. Test the transpose as well. Failure on both axes precludes the entire mixed binary hierarchy, while (1) still holds.

## Replay

Run `python3 -B grids_check.py`. It uses leaf bound eight and power-of-two splits already oriented with R≥C. The generator supplies hierarchical partitions only to the encoder. The decoder receives the center and a bitstream, with root activity indicated by whether the stream is empty. It recovers groups, anchor choices, and active children before reassembling the table. The encoder checks the two expectations in (3) by enumerating every anchor pair. Seed 8803 yields 30 examples through order 128, 56 active grids, 231 stopped children, 1,105 marked rows and 623 unmarked rows. The first order-64 example has no common binary product on either axis. These are exact encoding tests on finite examples. They do not construct the expensive identification tree.
