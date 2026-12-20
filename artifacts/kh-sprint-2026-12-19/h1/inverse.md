# Recovering a nearby sign Hadamard from sampled differences

This [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) argument improves the radius dependence of [the first encoding](local.md). The [cofactor method](cofactors.md) also works with known erasure patterns and gives a sharper logarithm. All matrices are labelled, and distance counts differing scalar entries. Logarithms in asymptotic bounds can have any fixed base greater than one.

## The local bound

Fix any d by d sign table A, even a nonorthogonal one, and K ≥ 1. The number of sign Hadamards B with distance at most Kd from A is

    exp(O(K² log²(2d))).

The decoder uses the fact that Bᵀ/d is its inverse. Let D=(A−B)/2, m=|supp D|=kd. If m=0 the decoder returns A. Otherwise choose h independent uniform cells (u_a,v_a) of supp D with replacement and let

    S_a = A[u_a,v_a] e_(u_a) e_(v_a)ᵀ,
    Dhat = (m/h) Σ_a S_a.

Thus E S_a = D/m. Encode m and the h ordered cells. The sign in S_a is available from A. Form the rational matrix

    Y = d (Aᵀ − 2 Dhatᵀ)^{-1}.

Reject a singular matrix or a zero entry of the inverse. Otherwise round each entry to the nearer sign. Below we show that for h = ceil(2^20 K² L), L = ceil(log₂(8d)), some list decodes to B. Thus there are at most 1+d²(d²)^h possibilities. No cross of entries of B is needed.

## The moment estimate

Set M = 2(Dhat−D)ᵀ B/d. Then Aᵀ−2 Dhatᵀ = (I−M) Bᵀ, so Y=B(I−M)^{-1} whenever defined. For each integer l in [1,L], each i,j, and p=ceil(L/l), put q=2pl. We have 2L ≤ q ≤ 4L. Write M = (2k/h) Σ_a (S_a−E S_a)ᵀ B. Expand the q sample positions in the 2p-th moment of (B M^l)[i,j]. The following estimates use the true fixed B, regardless of whether the decoder knows it.

* Any word in sample indices containing a singleton contributes zero. Condition on the other samples and use linearity in the centered singleton.
* After removing the prefactor (2k/h)^q, every word contributes at most 2^q in absolute value. Each factor S_a−E S_a is a signed combination of single-entry matrices with coefficient absolute sum at most two. With one signed cell in every position, an entry of each product B Sᵀ B ··· Sᵀ B is just a product of signs. This argument also covers repeated indices.
* At most q/2 distinct indices can occur in any surviving word. A word with r distinct indices is described by marking its r first occurrences, giving those values in at most h^r ways and identifying a previous occurrence at each other position in at most q^(q−r) ways. Since h ≥ q, summing over the marked subsets gives at most 2^q (hq)^(q/2) such words.

Consequently

    E |(B M^l)[i,j]|^(2p) ≤ (8k sqrt(q/h))^q.

The probability that this entry exceeds 8^(−l) in absolute value is at most (64k sqrt(q/h))^q ≤ 8^(−q). Since d² L 8^(−2L) < 1, a common list exists with every entry of every B M^l bounded by 8^(−l) in absolute value for 1 ≤ l ≤ L.

## Decoding the whole series

Use |·|_max for largest absolute entry and ‖·‖₁ for maximum absolute column sum. Since M^L=(Bᵀ/d) B M^L and each row of Bᵀ/d has absolute sum one, |M^L|_max ≤ 8^(−L) and ‖M^L‖₁ ≤ d 8^(−L) ≤ 1/8. Hence I−M is invertible, the Neumann series converges by grouping in blocks of length L, and

    |Y−B|_max ≤ Σ_(l=1)^L |B M^l|_max Σ_(a≥0) ‖M^L‖₁^a ≤ (1/7)(8/7) < 1.

Indeed each positive power index is uniquely l+aL with 1 ≤ l ≤ L, a ≥ 0. This proves the sign decoding claim. The small norm is needed only for M^L. M can have large norm.

## Query consequences

A distinct pair of sign Hadamards has distance at least d. For completeness, if D=(A−B)/2 and both are Hadamard, then D=−B Dᵀ A/d. A nonzero entry of D has magnitude one, at most |supp D|/d. See also [Crnković, Egan and Švob, Theorem 6.1 and references](https://arxiv.org/html/2511.07020v2#S6) for the trade bound.

For a fixed known Hadamard A, one can distinguish A from all other Hadamards at distance at most Kd with O(d K log²(2d)) probes. In the dyadic shell (ud/2,ud] a random cell sees a specified change with probability at least u/(2d), and a union bound over the local count requires O(d u log²(2d)) probes. Sum over powers u=1,2,...,2^ceil(log₂ K) in doubling order. This certificate is relative to A.

More generally let N₀ ≥ 2 be the size of any specified candidate family of sign Hadamards. There is a deterministic adaptive decision tree identifying the unknown member with

    O(d log(2d) sqrt(log N₀))

scalar probes. At a node with N ≥ 2 remaining candidates let p be the largest minority probability of either sign in any one cell under their uniform law. The cellwise majority sign table has mean distance at most p d² from a candidate. At least half the family is within 2p d² of that table. Also p d ≥ 1/4, since two independent candidates have expected distance at least d/2 and at most 2p d². Apply the local bound with K=max(1,2p d) to obtain log N=O((p d)² log²(2d)). Query a cell achieving p. Using natural logs, whichever sign appears, log N drops by at least −log(1−p)≥p. Thus sqrt(log N) drops by Ω(1/(d log(2d))) on every step. This proves the claimed bound, always capped by the d²-cell scan. In particular a family in one Kd-ball needs only O(d K log²(2d)) adaptive probes. The entire decision tree may be constructed by exhaustive uncharged computation. These are access-model bounds alone.

The argument applies to deterministic mask selection because an identified matrix suffices to choose a mask (for instance by exhaustive search using the peak guarantee). It does not lower-bound selection by the cost of identification. An adaptive selection lower bound Q against any fixed family would force log N₀ = Ω((Q/(d log(2d)))²). An O(K log^c(2d)) *uniform* local entropy bound would reduce the same adaptive identification argument to O(d log^(c+1)(2d)) probes by geometric decay of log N. Taking K=d shows that even this route to a query upper bound would imply a global exp(O(d log^c(2d))) upper count.

## Small example and boundary

Take d=4, A the Sylvester matrix with first row and column positive, and form B by changing the sign of the first row. Then m=4. An empirical list sampling its four changed cells equally often has Dhat=D and M=0. A list consisting solely of cell (1,1) instead has Dhat=4e₁e₁ᵀ. By the rank-one inverse formula, Y=A−2A[:,1]A[1,:], so entries of rows 2 to 4 are decoded incorrectly wherever A is positive. Sampling is an existence proof for an encoding, and the decoder needs the support list to be supplied. A scalar query algorithm cannot sample differences uniformly for free.
