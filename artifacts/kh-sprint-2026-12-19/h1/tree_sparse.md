# Recovering a supplied binary column tree in doubly logarithmic batches

Consider exactly the class T_n from the [hidden-child lower bound](hidden.md) and the [efficient recovery algorithm](tree.md). This version trades very expensive internal computation for a smaller number of adaptive batches.

**Claim.** For n=2^k, k≥1, deterministic exact reconstruction of an unknown T_n matrix with the column tree supplied takes at most

    2 ceil(log₂(2+k/log₂(2k)))

batches of n·polylog n scalar probes in total, with unlimited internal computation. Together with hidden.md this gives Θ(log log n) batches for selection on this promised family in the query model. The leading constants in the batch bounds differ. Here enumeration and a search for probe lists are uncharged. This does not give the time bound of H1. The faster internal computation of tree.md uses more batches. At n=1 a single probe suffices.

## States of a node

Write J for any interval in the full binary column tree and s=|J|. Each matrix in T_n has, up to row signs, exactly s distinct rows on J, each occurring on n/s physical rows. We call these projective rows states. At the root orthogonality gives distinct states. At any internal node the sign-normalized rows are given up to ordering by

    (X[u,:], (−1)^e Y[u,:]),    0≤u<s/2,    e=0,1,

up to an overall sign, where X and Y belong to T_{s/2}. The states with the same u give the same state in each child, and different u give different states in each child. Thus multiplicities double going down. Different states have projective relative Hamming distance 1/2. The distance used here is the minimum of ordinary relative Hamming distances over the two global signs. It obeys the triangle inequality by composing signs.

Each state has an intrinsic label, the ratios of the entries at positions 1,2,4,...,s/2 to the entry at 0, all positions local to J. The empty label is used at size one. At an internal node the initial bits distinguish u by induction on the left child, and the last bit changes sign with e. Thus the labels are exactly all log₂ s bit strings. These are the fingerprints of tree.md. In particular the list of possible labels is known independently of the matrix.

Record a transition for a state by giving its two child labels. For any physical representative, reading the local label and both child labels requires at most 3(k+1) probes. The last bit of the parent label specifies the relative signs between the two child anchors. Thus given the root label and anchor sign of each physical row and all transitions, every entry is determined by following the path to its column. There are nk states at internal nodes, counted with their node names.

## From an approximate matrix to observed transitions

Let B∈T_n be known and A∈T_n be the actual input. Let D be their ordinary entry Hamming distance. The following one batch based only on B leaves at most

    8 k² D/n

unknown transitions of A. It also learns the physical root labels and anchor signs. The bound is relative to the true input, without any prior need to know D.

Choose a representative physical row for every state of B. Start with all physical rows at the root. At every parent, for each pair of states having the same u in the display above, pass the representative of one to the left child and the representative of the other to the right child. Either fixed choice works. The result in each child is one representative per state. Crucially, each representative continues to only **one** child. In a single batch read the actual state and both actual child labels at each of these preselected internal representatives, retaining the root anchors too. Store every observed transition of A by its actual node and label. This costs at most 3(k+1)nk probes.

For the analysis, match a state of B on J to the state of A on J at projective distance strictly less than 1/8, if there is one. Such matches are unique and injective by distance 1/2. An unmatched state of B forces at least s/8 ordinary differing entries on each of n/s physical rows. Hence at any fixed depth there are at most 8D/n unmatched states of B, summing over the disjoint column intervals.

Count a representative as erroneous if its B state is unmatched or its actual A state differs from the match. There are at most 8D/n erroneous root representatives since each forces at least n/8 differing entries on its physical row. A correct parent representative passes an actual child state at projective distance strictly less than 1/4 from its reference child state, by restricting the witnessing comparison on the parent to one half. If the reference child state is matched, this actual child state equals its match, since two different actual states have distance 1/2>1/4+1/8. Thus the number of erroneous representatives at depth j+1 exceeds the number at depth j by at most the number of unmatched child states. The choice of passing each representative just once is essential to this count.

At depth j≤k−1 the number of erroneous representatives is at most (j+1)8D/n. All correct representatives observe distinct actual states in their respective nodes by injectivity. The number of missing transitions is therefore at most the sum of these error counts across internal levels, at most 8 k² D/n. This argument would not follow from querying an arbitrary representative independently at every node.

## Where the remaining uncertainty lies

Maintain the set of candidates in T_n consistent with all replies. It is finite and can be enumerated by the grammar. After a representative batch, let H be the number of states with no observed transition. The number of candidates is at most n^(2H) since each unknown transition has at most n² ordered child-label choices and the root information is known. Even if different descriptions generate one matrix, the transitions and root data determine a single matrix.

Compute a set of live cells by following the path of every physical entry until its first unknown transition, including that cell in the set precisely when this happens. Outside the set all candidates agree. At an unknown state on a node of size s, at most n/s physical rows can reach that state by known transitions. Indeed every completion must send those rows to that state and the total multiplicity is n/s. Each such row contributes at most s cells whose paths can encounter that unknown transition. The live set has size at most nH.

To initialize before any representative batch, put H=nk and take all n² cells live. In this initial phase also allow (2n)^n assignments of the physical root data. In every phase the logarithm of the number of candidates is at most 4kH, including the initial phase, by these counts. The inequality n²≤nH holds initially.

## Two batches per phase

Stop when the candidate is unique. Otherwise H≥1 and the live set is nonempty. Set Q=1024 n k^6. For the first batch of the phase there exists a list of Q live cells hitting the difference set of every candidate pair at ordinary Hamming distance greater than

    D_* = 16 k n H² / Q.

Indeed Q independent uniform live probes miss such a pair with probability at most exp(−Q D_*/(nH))=exp(−16kH). There are at most exp(8kH) pairs. Find a suitable list deterministically by finite search before making any probes, or read the full live set when smaller. All remaining candidates after this batch are within D_* of each other.

Choose any surviving B. Use the representative batch just proved, retaining all known transitions. The new number H' of missing transitions satisfies

    H' ≤ 8 k² D_*/n = 128 k³ H²/Q.

Thus if u=H/(nk) then u'≤u²/(8k²). Initially u=1. After t phases the number of missing transitions is at most nk/(8k²)^(2^t−1). For t=ceil(log₂(2+k/log₂(2k))) this is strictly less than one, since (2^t−1)log₂(8k²)>k+log₂ k. The matrix is then determined. Each phase uses at most Q+3(k+1)nk probes. All queries in either batch are fixed before its responses, as required.

## Scope and example

For the order-four rows ++++, ++−−, +−+−, +−−+, pass rows one and three to the left and rows two and four to the right. Both children still receive both states. A root error can then follow at most one child path. Passing rows one and three to both children, which is valid for [exact recovery](tree.md), would allow a single error to spread.

For a larger example let B be order-1024 Walsh in natural order, and let A swap physical rows 0 and 513. They differ in 1,024 cells. Passing the smaller representative to both children chooses physical rows 0 through s−1 at every width s. Every proper internal interval now sees label 1 twice and misses label 0, giving 1,022 missing transitions, beyond the bound 8·10². Splitting the representatives as above leaves 18 missing transitions. The [small replay](tree_sparse_check.py) separately checks 2,304 order-four pairs and 40 batches through order 128. The exhaustive search for lists is an existence and probe-count argument.

This argument uses the supplied tree for state labels, matching and finite search. It neither recovers an unknown tree nor supplies efficient construction of the hitting lists or the surviving reference matrix. After reconstruction the weighted composition of compact.md gives mask selection, but the unrestricted internal work of this query algorithm remains a separate cost.
