# A deterministic selector for a sparse or truncatable bank

Fix any constant B≥0. Let τ=min(K,⌊√K (log₂ K)^B⌋) for K≥2 and T=2^τ. Under the binary-rank-at-most-K+1 promise of probes.md, the exact H1 mask can be found with charged d poly_B(K)+md poly_B(log(4md)) work whenever the m bank rows have at most mT active coordinates in their union. More generally, use supplied truncations, or truncations found within the charged time, y_i of the x_i whose support union has that size and which meet

    √(2 ln(2md)) ‖y_i‖₂ + ‖x_i−y_i‖₁ ≤ √(2 ln(4md)) ‖x_i‖₂

for every i. For example one can test these conditions on the T largest entries in absolute value of each row. This is a sufficient condition for the selector. Existence of some suitable joint truncation does not give an efficient search for it. For the integer implementation one may enlarge τ to min(K,⌈√K⌉⌈log₂K⌉^{⌈B⌉}). The same number of trims still suffices. Sort each row and test its prefixes up to the enlarged budget if needed. Exact all-matrix recovery is not required.

## Small-dimensional lists

For every r≤τ build poly_B(K) maps E:G→F₂^r so some E is injective on each r-space U. First consider r≤√K/16. As in hitting.md, its raw map takes the ambient size to ℓ=3m₀⌈r/m₀⌉≤3r+3m₀, where m₀=⌈log₂(4K+2)⌉. For the smaller ambient choose a greedy list of maps to r bits hitting each full-column-rank ℓ×r generator. Enumerate every candidate and every generator. A random binary r×ℓ matrix works for a given generator with probability ∏_(i=1)^r(1−2^(−i))>1/4, so O(1+ℓr) greedy choices suffice. Even comparing all pairs each time costs at most 2^(2ℓr) poly(K)≤d poly(K) for sufficiently large K, since 2ℓr≤6K/256+o(K). This also works for any initial ambient of dimension at most K. Rank zero needs the zero map.

For r≤τ use ⌈B⌉+1 levels of the partial trim in moore.md, giving maps with r+c rows where c=O_B(r/(log K)^(⌈B⌉+1)+log K)=o(√K). Cap the output by identity if necessary so r+c≤K. For sufficiently large K, apply the preceding small-rank construction to c in ambient r+c. Given a good A from the first list, one of these maps F is injective on (AU)^⊥. Compose A with the r×(r+c) matrix whose rows span ker F, discarding F of rank below c. This is the exact dual trim of hitting.md. The list contains a map injective on U. All dimensions are generated with the charged bound, including the greedy searches. If the inequalities needed for the search fail, direct full-table processing covers only a bounded set of K for fixed B.

## Restricting the last pivot

Follow the pivot and collision procedure in probes.md. Only the case of K independent pivots without collisions needs new work. In its Walsh coordinates the nonzero residual, if present, has support containing a full (x+U)×(y+U^⊥) through each changed entry, for some fixed U. Translate the active support union S into those coordinates.

* For each map E on r≤τ probe (x,EᵀEx) at all x∈G. If dim U=r choose E injective on U. The image of EᵀE(U) in G/U^⊥ is onto. Indeed Eu≠0 for u≠0 in U and some Ew pairs nontrivially with Eu because E(U) is the entire target. Thus the probes meet every requested pair of cosets.
* For every full-rank map E at r=τ probe ker E times S. If dim U>τ, choose a τ-space in U and an E injective on that space. It follows that ker E+U=G, so every changed active column gives a hit. Each grid uses at most (d/T)mT=md probes.

A hit extends the pivots and recovers the whole matrix as in probes.md. Apply the rank-padded Walsh selector to the original bank. A miss certifies that the actual matrix equals the predicted Walsh table on S, after accounting for the known row and column signs and permutations. Sign the truncated bank by the verified Walsh selector at the tighter √(2 ln(2md)) threshold. For each unnormalized row, the omitted coordinates contribute at most their absolute sum, yielding exactly the H1 bound by the stated test. All decisions can be deterministic and the residual outside S can remain unknown.

This leaves open the unrestricted bank even at this rank promise.

Run `python3 -B sparse_check.py` here. The small complete map lists verify 3,978 graph images and 11,751 grids on four and five bits. The setup and asymptotic selector are proved above.
