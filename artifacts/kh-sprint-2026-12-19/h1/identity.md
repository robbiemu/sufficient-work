# The leading cost on a specified Walsh transcript

Consider the zero-fixing column-permutation promise and the positive ramp from [the typical-permutation result](permutations.md). Let d=2^K, with K large. Give the row labels and x_i=1+i/d for 0≤i<d, and charge every scalar sign probe, including preprocessing. The unknown table has entries χ_t(π(i))=(−1)^{t·π(i)}, where the dot product uses the K binary digits. The algorithm must deterministically return a mask for H1 on every allowed π. Its cost here is **on the identity run**, with unrestricted computation between probes. Define q_id as the minimum such cost. Then

    dK/4 − (9/4)d log₂ K − O(d) ≤ q_id ≤ dK/4 − (1/4)d log₂ K + O(d).

In particular q_id=dK/4−Θ(d log K). The leading constant differs from the typical-permutation constant one in permutations.md. The lower bound applies also to every selector for arbitrary raw sign Hadamards on this input. The upper bound uses the permutation promise. This gives no lower bound outside the near-linear time target.

## Upper bound

Split the digits into h high and ℓ=K−h low, with h=⌈K/2−(log₂ K)/2+2⌉. For large K we have 0<h≤ℓ. Write the high word as a, the first h low digits as b and the other ℓ−h digits as c. Use s_i=(−1)^{a·b}. Query at i every high basis bit **which is zero in i**. Query also the linear form on b with coefficients a, using the a of the physical index. This costs at most dh/2+d probes.

If any answer differs from the identity, read all basis rows and recover π. Exhaustive search then works. Indeed, for uniform independent signs, the two-sided tail bound on each unnormalized score at T=√(2 ln(4d)) ‖x‖₂ is at most 1/(2d) by cosh(z)≤exp(z²/2), and a union bound gives existence. This branch does not affect the cost on the identity.

Otherwise the high ones of π(i) are a subset of those of i for every i. The total numbers of ones coincide by permutation, so every high word is preserved. The remaining query ensures s_{π(i)}=s_i. Thus the unknown reordering moves the ramp by less than 2^ℓ/d per coordinate. At every row the score differs from its identity value by at most 2^ℓ after reindexing.

The unnormalized Walsh transform of s has maximum magnitude 2^ℓ. The sum over b forces a to equal the frequency on b, the sum over c is zero except at zero frequency, and the two sums contribute 2^h and 2^{ℓ−h}. The ramp is a linear combination of characters with coefficient absolute sum less than two, by expanding its jth digit as (1−χ_{e_j})/2. Multiplication by a character translates the Walsh transform. The identity score is therefore bounded by 2·2^ℓ. The total bound 3·2^ℓ≤(3/4)√(dK) is smaller than T.

## A disjoint-cycle bound

Fix a successful identity transcript, its output s and a_i=s_i x_i. Draw an arc i→j if j is an allowed label for physical column i. In other words χ_t(j)=χ_t(i) at every row t queried there. To enforce π(0)=0 restrict the graph to nonzero labels and vertices. A disjoint collection of nontrivial directed simple cycles can be used in any subcollection, fixing every other label. Each such permutation preserves the whole adaptive transcript by determinism. When cycle C is used, its change in the score at row t is

    Δ_C(t) = Σ_{i→j in C} (a_i−a_j) χ_t(j).

The range over all subcollections at that row has length Σ_C |Δ_C(t)| and lies within [−T,T]. Averaging over t and extracting the Walsh coefficient at each target j gives

    Σ_C max_{i→j in C} |a_i−a_j| ≤ 2T.                              (1)

Here targets in a simple cycle are distinct. No independence or random-sign hypothesis on the output is needed. Moreover |a_i−a_j|≥|i−j|/d.

## Deleting few vertices to obtain triangular matrices

Now use h=⌊K/2−(9/2)log₂ K⌋ high digits and ℓ=K−h low digits. Delete loops and all arcs except those within the same low-word slice. Each remaining arc has |i−j|/d≥2^(−h). Find a maximal collection of vertex-disjoint directed cycles of length at most K³ in this whole graph. By (1) there are at most 2T·2^h cycles. Deleting their vertices costs at most

    2T·2^h K³ = O(d/K),

since T=O(√(dK)). Maximality leaves no directed cycles of length ≤K³.

The rest can be made acyclic by deleting another O(d/K) vertices. The following elementary argument works on any such directed graph with at most d vertices. On a current induced subgraph of m≥2 vertices choose any vertex v and set r=⌊K³/2⌋. The balls of directed distance at most r forward and backward from v intersect just at v. Otherwise there is a nonempty closed walk of length ≤2r, hence a short cycle. Choose the direction in which the ball has size at most (m+1)/2≤3m/4. Write B_j for the balls of that direction at radii j. Some j<r has

    |B_{j+1} \ B_j| ≤ (d^{1/r}−1)|B_j| = O(K^(−2)) |B_j|,

because the product of successive size ratios is |B_r|≤d. Delete the boundary B_{j+1} \ B_j. Between B_j and the rest of the surviving vertices there can be arcs in at most one direction, by the definition of a directed ball. Recurse separately on those two parts, stopping at size at most one. No cycle can cross the separation. Each vertex belongs to a charged part B_j at most O(K) times, because that part has size at most 3m/4. Summing proves the deletion bound.

## Rank in each slice

Let q_i be the number of probes in column i along the identity transcript and P_i the row labels queried there. Within any slice let V be the surviving vertices. Over the binary field the row vector on label choices z given by

    f_i(z) = ∏_{t∈P_i} (1+t·(z⊕i))

indicates the allowed labels of i and has degree at most q_i in the h high digits after the low digits have been fixed. The matrix (f_i(j))_{i,j∈V} has diagonal one and is triangular in a topological order, so its rows are independent, including every subset. Thus for 0≤q<h the number of surviving rows with q_i≤q here is at most Σ_{p=0}^q binom(h,p), the number of squarefree monomials of degree ≤q. Summing the tail inequalities gives

    Σ_{i∈V} q_i ≥ Σ_{q=0}^{h−1} (|V| − Σ_{p=0}^q binom(h,p))
                = h|V| − h·2^{h−1}.

Sum over the 2^ℓ slices. Excluding zero and both rounds of deletions costs O(d/K) vertices, so the query count is at least dh/2−O(d), as claimed.

## Example and limit

At K=4 take h=ℓ=2 for illustration, with s(a,b)=(−1)^{a·b}. Probing only the high zero bits enforces identical high words. The extra bit still permits swapping the labels 1 and 2, both in high word zero. Their ramp entries differ by 1/16. That swap changes the score by (1/16)(χ_t(1)−χ_t(2)) up to sign, averaging 1/16 in absolute value. The two orders need not be distinguished by the mask. At the other extreme, without the unknown-permutation promise the high-bit queries say nothing directly about an unobserved nonbasis row, so this upper algorithm is not justified.

Run `python3 -B identity_check.py` for finite calculations of the small example, the cycle range and triangular rank arguments, and the deletion procedure. These checks do not establish the asymptotic estimates.
