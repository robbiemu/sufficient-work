# A probe bound for overlapping Hadamard trades

Consider a nonempty promised family F of labelled sign Hadamards of order d. This note charges all probes to the unknown table and leaves the cost of computing from the promise unrestricted. There is no assumption on the fixed bank. Identification suffices for the [H1 peak inequality](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by exhaustive search and the usual random-sign union bound. This gives probe upper bounds only.

For each ordered pair of different rows i,k, make any collection of disjoint pairs of columns j,l such that

    B_ij B_kj = −B_il B_kl     for every B in F.

Write u_ij for the number of k at which j is left unpaired for target i. These pairings can be chosen separately for each i,k. Only equality of the product functions up to a minus sign is required, so comparing their signed patterns over the family gives a cheapest first test for a proposed construction.

Let C_d = 2 H_{d+1} − 1, where H_s is the harmonic sum. Let v be the number of varying cells. Then the dimension q of the affine hull over the binary field, with negative signs read as ones, satisfies

    q ≤ (C_d v + Σ_{ij varying} u_ij)/d.                              (1)

In particular F can be identified by at most this many *nonadaptive* probes, since a coordinate information set for the affine hull suffices. If all but b products per row pair cancel universally, q ≤ C_d v/d + b(d−1). The first term is O(K log(2d)) when v ≤ Kd. There is also a weighted local version below.

## Proof by exposing rows

Fix A in F. Regard each cell as a binary linear form f_ij on the direction space of the affine hull, so a candidate has entries A_ij (−1)^{f_ij(z)}. A universal cancellation implies

    A_ij A_kj = −A_il A_kl,      f_ij + f_kj = f_il + f_kl.

The second identity holds because the differences from A of the actual family span the direction space. Members of the whole affine hull need not be Hadamards.

Start by quotienting the space of forms by any subspace W, and let V_i be the columns with nonzero form in row i after this initial quotient. Put v_i=|V_i| and b_i=Σ_{j in V_i} u_ij. We prove

    dim(span of all f_ij modulo W) ≤ (C_d Σ_i v_i + Σ_i b_i)/d.        (2)

Fix a target row i with v_i>0. Expose the other d−1 rows in uniform random order, adding all their forms to the quotient subspace. At any stage group the columns of row i by equality of their current forms in the quotient, leaving out the zero class. Let L be the number of groups. Their total size is at most v_i. For a group S of size s and k≠i put

    c_kS = Σ_{j in S} A_ij A_kj,       Σ_{k≠i} c_kS²/s = d−s.

The latter identity is Parseval for the vector equal to A_i on S and zero elsewhere. Call S moved by k if adjoining all forms of row k to the current quotient subspace merges S with at least one other group or sends it to zero. Previously exposed k move nothing. If S is unmoved by k, a matched column j in S must have its partner in S by the equality of the two sums of forms after adjoining row k. Hence |c_kS| is at most the number of columns in S left unmatched for i,k. Since c_kS²/s ≤ |c_kS|,

    Σ_{k≠i} Σ_{S unmoved by k} c_kS²/s ≤ b_i.

Put p_S = (1/d) Σ_{k moving S} c_kS²/s. We have 0 ≤ p_S ≤ 1 and Σ_S p_S ≥ L−a, where a=(v_i+b_i)/d. The number m_S of k moving S is at least d p_S/s because c_kS²/s ≤ s. Cauchy–Schwarz now gives

    Σ_S m_S ≥ d Σ_S p_S/s ≥ d (Σ_S √p_S)²/v_i ≥ d (L−a)_+²/v_i.

Adjoining a row that moves h groups decreases L by at least h/2. Each resulting nonzero class involving a moved group was formed by merging at least two, while disappearing into zero loses the whole group. With at most d choices of the next unexposed row, the expected drop is at least (L−a)_+²/(2v_i).

If M_t denotes the expected number of groups after t exposures, convexity gives

    M_{t+1} ≤ M_t − (M_t−a)_+²/(2v_i),        M_t ≤ a + 2v_i/(t+2).

For the second assertion start with M_0≤v_i. On [0,v_i] the function x ↦ x−x²/(2v_i) is increasing. Apply it to (M_t−a)_+ and use (t+1)(t+3) ≤ (t+2)². A row with v_i=0 contributes nothing.

Now expose *all* d rows in one uniform permutation. Conditional on row i having t predecessors, they have the law just analyzed. The rank increase at i is at most the number of distinct nonzero classes. Averaging over its uniform position yields a total contribution at most

    (v_i+b_i)/d + (2v_i/d)(H_{d+1}−1).

Summing proves (2). Taking W zero proves (1).

## Local entropy and unfamiliar subfamilies

For any nonnegative costs w_ij a minimum-cost information set has total cost at most

    (1/d) Σ_{ij} (C_d + u_ij) w_ij.                                     (3)

Indeed greedily add independent forms in increasing cost order. For every t≥0 the chosen forms of cost >t number exactly the rank remaining after quotienting by the span of all forms of cost ≤t. Apply (2), noting V_i contains only columns costing >t, and integrate over t.

For any distribution on F choose w_ij equal to the binary entropy of the marginal in cell ij. Subadditivity on the information set gives

    H(B) ≤ (1/d) Σ_{ij} (C_d + u_ij) H(B_ij).                             (4)

In particular, for u_ij ≤ u and an arbitrary sign center, if M≥1 candidates in F lie within rd changed cells on Kd available positions (all agree off them), use the uniform distribution on these M and marginal disagreement probabilities p_ij. For 0<r≤K, Σ p_ij ≤ rd and H₂(p) ≤ p log₂(e/p). Concavity and monotonicity of this last bound yield

    log₂ M ≤ (C_d + u) r log₂(e K/r).                                   (5)

Pairings promised for a larger family work for every subfamily. If all members of a putative hard family are products of any subsets of a fixed collection of switches applied to a common base and *all* such products are legal Hadamards, the family lies inside a single binary affine family of Hadamards. Such a full affine family has u=0. Indeed for each row pair the identity of orthogonality on the entire direction space separates by binary characters f_ij+f_kj. The signs of the coefficients balance in every class and can be matched with their opposites. Conversely universal complete pairings imply that the entire affine hull consists of Hadamards. Overlapping switches and high-weight parities are allowed.

The local estimate rules out the requisite high local entropy for one affine family, even if the family being counted is a thin non-affine subfamily in a Hamming ball. It also controls unions of L such families by adding log₂ L. The assumption that a single promise gives the pairings matters. Choosing new pairings separately for each unknown input gives no query bound.

## Examples and failure

For powers of two there is an affine family varying on all d² cells with dimension d+(d/2) log₂ d. Start with the two signs at order one. Given independent U,V of order n from the previous family and n signs ε_i, use rows

    (U_i,V_i),     ε_i (U_i,−V_i)     for 1≤i≤n.

All rows are orthogonal, the binary coordinates depend affinely on the parameters, and U,V and ε are recoverable. This gives q(2n)=2q(n)+n. In particular order four has 2^8=256 labelled members. Its dimension has the same growth as (1), although allowing arbitrary candidate-dependent row permutations in a doubling construction can increase entropy further.

At the other boundary take all row and column permutations and sign changes of a fixed Hadamard, d≥4. A given pair of distinct columns cannot universally cancel for a row pair. The two column products can be made equal by permuting columns since d/2≥2. Moreover the affine dimension is at least (d−1)². For any chosen two rows and columns, permutations place a submatrix with odd binary parity there, possible since the products of the two rows take both signs. The binary sum of that table, its row swap, its column swap and its double swap is exactly the indicator of the chosen 2-by-2 rectangle. Using row and column anchors gives (d−1)² independent such indicators. Thus rank can be quadratic even though the log count is at most 2d + 2 log₂(d!).

A direct pairwise entropy analogue also fails on that orbit. Under independent uniform permutations and signs one row is uniform in {±1}^d. For two rows X,Y the vector X times Y is uniform balanced and independent of X by the uniform column signs. Hence I(X;Y)=d−log₂ binom(d,d/2)=O(log d), far below a constant fraction of the initial entropy d despite many later dependencies. A proposed unrestricted entropy argument would have to capture such later dependencies.

## Replay

Run `python3 -B pair_check.py`. The affine order-four construction has 256 matrices of dimension 8 and zero unmatched products. The full signed and permuted order-four orbit has 768 matrices of dimension 11 and 48 unmatched products. Its first two rows take all 96 ordered orthogonal sign pairs equally often. For a non-affine intermediate example, start with order-sixteen Walsh, rotate the first three columns cyclically, and optionally negate any single row or column. Those 99 matrices have dimension 33 and 768 unmatched products, against 3,840 total products. The test also checks all orthogonalities, (2) at 50 seeded quotients per family, and the one-step drift inequality at 141, 123 and 750 sampled stages respectively.
