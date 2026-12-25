### Dimension forced by strict row-distance constraints

Assume a nonempty real matrix X with m rows, d columns and positive integer radii satisfies dist(x_i,U) < r_i for each row. Write R = Σ r_i². Projecting each row onto U gives a matrix Y of rank at most dim U with ‖X−Y‖_F < √R. We may transpose both matrices so the narrower dimension p = min(m,d) comes last. Any validation directions are already counted in dim U.

The checker rounds S X to integers A, chooses any bounded nonzero integer p-by-p matrix Q, and rounds A Q / h to integers B. It counts the inexact entries a and b at the two stages. The maximum absolute row sum g of QᵀQ bounds ‖Q‖₂² and is positive. Triangle and submultiplicative inequalities give

    2 ‖h B − S Y Q‖_F < √(4gS²R) + √(g a) + √(h² b).

The reported error4_upper E rounds the square on the right outward, rounding up each cross-product square root separately. All products used for the certificate are integer products. Each dot sums at most 1,152 products of factors of magnitude at most 2²⁶, so the sum of absolute values is below 2⁶³. The Q proposal from floating-point eigenvectors carries no accuracy assumption. Binary32 decoding uses signed mantissas and powers of two, including for subnormals.

Put H = BᵀB, sorted descending diagonal D, and F = Σ_{i≠j} H_ij². If dim U ≤ k < p, choose a rank-k orthogonal projector P containing the row space of Y Q. Then h² tr((I−P)H) ≤ ‖h B − S Y Q‖_F². Because P has diagonal entries in [0,1] summing to k, its diagonal contribution to tr(PH) is at most the top k entries of D. Its off-diagonal squared sum is k − Σ_i P_ii² ≤ k(p−k)/p. Cauchy–Schwarz therefore requires

    4 h² (Σ_{j>k} D_j − √(F k(p−k)/p)) < E.

A nonnegative gap 4 h² Σ_{j>k} D_j − E whose square times p is at least (4 h²)² F k(p−k) rules out rank ≤ k, including equality. The checker returns the first unexcluded rank, or p if all smaller ranks are excluded. Zero dimensions give the trivial bound. A small independent replay checks the scalar arithmetic given the stored Gram summaries. Establishing that the summaries come from the features requires the input and the integer matrix calculations.

For X = 2I₄ and r_i = 1 the rank-three squared tail is exactly four, so strict distances force dimension four. With weak inequalities the hyperplane perpendicular to (1,1,1,1) has all four distances exactly one. For X = 3I₃ and r_i = 2, rank one is impossible and the plane perpendicular to (1,1,1) attains distance √3 on every row. In general the aggregate squared constraint alone need not guarantee each row's constraint, so this is only a lower bound.
