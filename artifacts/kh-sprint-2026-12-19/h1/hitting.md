# A binary hitting set by contracting field symbols

For [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) we need a set of addresses for the [last rank pivot](probes.md#adaptive-recovery-at-rank-at-most-one-above-walsh). All dimension parameters below refer to binary dimensions unless specified. Set d=2^K. There is a uniform deterministic algorithm listing a set meeting *all* systems Bz=c with K independent binary equations on 2K bits in

    d · 2^{O((log K)^2 / log log K)}

work. This applies to all paired flats in [the pivot construction](probes.md). The resulting time at binary rank at most K+1 is the displayed term plus O(md(1+K)) for selection and transformation. The overhead over d still exceeds poly(K). Here the local parameter m below is a field degree, separate from the bank size in that time bound. The construction uses Frobenius powers as in [Cheraghchi–Indyk, Theorem 12 and Appendix A](https://eccc.weizmann.ac.il/report/2015/076/download/) and two evaluations as in [Cohen–Doron–Goldgraber, §4.1](https://arxiv.org/pdf/2609.32834). The grouping of binary rows in the second evaluation, the lost-rank repair and dual recursion are the additional steps here. A short list alone leaves open the time needed to build it at growing ranks, as illustrated by the fixed-rank dependence of [Goyal and Guruswami](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FSTTCS.2026.34).

## A lossy map and its exact repair

Use m=⌈log₂(4K+2)⌉ and q=2^m, Q=q³. At any step the ambient dimension n≤2K and the target rank 1≤r≤min(K,n). We need a list of binary linear maps to r bits, one of which is injective on any given r-dimensional subspace U. All lists are generated independently of U.

Let N be the least power of two at least n, and take g(Z) irreducible of degree N over F_Q. Encode a vector x as P_x(Z)=∑_{a<n} x_a Z^a. For b=⌈r/m⌉ define

    f_{x,j}(Z) = P_x(Z)^{q^j} mod g(Z),    0 ≤ j < b.

For a fixed binary basis x_1,…,x_r of U, take the square matrix with columns i and the first r rows (j,u) in lexicographic order, 0≤u<m. Its entries are f_{x_i,j}(s)^{2^u}. The determinant as a polynomial in s is nonzero. Indeed at s=Z mod g its entries are P_{x_i}(s)^{2^{mj+u}} and the arguments P_{x_i}(s) are binary independent since deg P_x < N. A row dependence would give a nonzero linearized polynomial of degree ≤2^{r−1} vanishing on 2^r distinct field elements. Its degree as a determinant polynomial in s is at most (N−1)b(q−1)<Q, so it is nonzero at some s∈F_Q.

Thus the raw evaluation maps x ↦ (f_{x,j}(s))_j, listed over all s, are binary-linear and injective on U for at least one s. The output uses 3mb binary rows. To save rows, fix a basis c_1,c_2,c_3 of F_Q over F_q and expand f_{x,j}(s)=∑_v c_v z_{x,j,v}. For every t∈F_q³ use the map

    x ↦ (∑_v t_v z_{x,j,v})_{0≤j<b}

to mb binary rows. For a good s, repeat the determinant construction with these new symbols, giving a polynomial D in three variables. At t=c over the extension it equals the earlier nonzero determinant. Its total degree is at most b(q−1). The multiplicity at t is at least the corank of the evaluated matrix. Constant invertible row operations make that many entire rows vanish there, so the determinant expanded around t has no term of smaller total degree. Also the binary rank loss of the contracted map on U is at most this corank. Every independent binary relation on the columns remains such a relation on all their conjugates, and binary-independent relations stay independent after scalar extension. By [Dvir–Kopparty–Saraf–Sudan, Lemma 8](https://arxiv.org/pdf/0901.2529), average multiplicity over F_q³ is at most b(q−1)/q < b. Some contraction therefore loses at most b−1 dimensions.

Append an independently chosen raw evaluation map with target b. For the good contracted map just found, its kernel inside U has dimension ≤b and can be extended to a b-dimensional subspace. Some raw map is injective on this extension. The concatenation is injective on U. The whole family has at most Q³ maps by listing both field evaluations and all t. The number of rows is

    T = mb + 3m⌈b/m⌉,    0 ≤ T−r ≤ 3r/m + 4m + 3.

## Removing the overhead

Use the preceding construction for r≥m² and m≥16. Write h=T−r≤8r/m≤r/2. The next problem has ambient T≤2K and target h≤K. For each full-row-rank h×T map F of a recursively constructed list, take an r×T matrix R with rows a basis of ker F. List RE for each concatenated map E. To prove coverage, fix U and take a good E, so EU has dimension r. Choose F injective on (EU)^⊥. Then ker F and (EU)^⊥ intersect trivially and their dimensions sum to T. Taking orthogonal complements, ker R=(ker F)^⊥ intersects EU trivially. Thus RE is injective on U.

If m<16 use direct enumeration as a bounded case. For r<m² take only a raw evaluation map with target r, reducing the ambient to L=3m⌈r/m⌉=O(m²). In this small ambient construct O(m⁴) binary r×L maps by greedy covering. Enumerate all full-column-rank L×r generator matrices of subspaces and all candidate maps. A random map is injective on any fixed generator with probability ∏_{i=1}^r(1−2^{−i})>1/4 by bounding the factors after the first by one minus the sum of the tails. At each step take the first map covering the most uncovered generators. There are at most 2^{Lr} generators, so O(Lr+1) steps suffice. Generation costs 2^{O(m⁴)}=2^{o(K)}. This terminal list may be generated only once since dimensions never depend on any selected map.

There are O(log K/log log K) levels as K grows. Each level contributes polynomially many maps, and each matrix product and kernel basis construction costs poly(K). All intermediate, terminal and final maps can be listed by the stated setup cost plus 2^{O(log² K / log log K)}. At the top, take n=2K and r=K. For each map A enumerate all Aᵀw for binary K-vectors w. For any rank-K system Bz=c choose A injective on im Bᵀ. Then BAᵀ is invertible and this enumeration hits the system. The enumeration and lookup overhead per point is poly(K). The setup cost fits inside d asymptotically. In an implementation with word addresses of O(log d) bits the small exhaustive search uses O(m⁴)=O(K) bits per index.

## Fields and implementation

Construct F_q and F_Q by enumerating monic binary polynomials of degree m and monic cubics over F_q, respectively, testing all possible proper factors. This costs poly(K). To obtain the degree-N irreducible over F_Q, build a tower of quadratic extensions. In a current field L, choose a with absolute trace one by scanning a binary basis. The trace is a nonzero linear map because its defining polynomial has degree |L|/2. Hence X²+X+a has no root as Tr(u²+u)=0. After adjoining a root at each of log₂ N steps the last root has degree N over F_Q. Any proper subfield containing F_Q would be in the previous field since N is a power of two. Compute its minimal polynomial by linear algebra on powers. Use g=Z for N=1. All arithmetic costs poly(K) by elementary binary polynomial and tower operations, including repeated squaring for each f. To list the binary matrices, apply each map to the coordinate vectors.

## Where the rank loss is sharp

Consider the stacked conjugate determinant condition by itself. For 2b≤q choose 2b distinct field elements α_j, β_j of F_q, one pair per block. In the three coordinates over F_q use the binary subspace

    W_j={(x+x², α_j x+β_j x², 0) : x∈F_q}.

The map from x is injective. Vanishing of the first entry forces x=0 or 1, and at 1 the second entry is nonzero. Embed in F_Q by the chosen basis. For r=mb the direct sum over the b blocks has invertible stacked determinant by the same linearized polynomial argument in each m-row block.

Every common contraction t loses at least b−1 binary dimensions here. The scalar map in block j is

    x ↦ (t₁+α_j t₂)x + (t₁+β_j t₂)x².

Two nonzero coefficients give a one-dimensional kernel. For t₂≠0, at most one block has a zero coefficient, and in that block the map is bijective. Taking t₂=1 and t₁=α₁ attains loss b−1. With t₁=t₂=0 the entire map is zero. This is a limitation of the determinant premise alone. The example does not show that the uncontracted evaluations of a single input space realize these bad examples across all seeds.

## A sufficient improvement

Suppose, for every ambient n≤2K and K^0.49≤r≤min(n,K), a uniform deterministic procedure taking 2^{o(K)} setup time could list poly(K) binary maps to at most r+C r^{1−δ} rows, with one map losing at most C r^{1−δ} dimensions on each r-space. Here C and δ>0 are absolute constants, and one may reduce δ to at most 1/2. Pad the outputs to a common length of at least r. Repair with the raw map of target ceil(C r^{1−δ}), adding at most three times that number plus 3m rows. For large K the next dual target is at most r^{1−δ/2}. After a constant number of rounds depending on δ, the target falls below K^0.49. There the raw output length is O(K^0.49) and terminal greedy enumeration takes 2^{O(K^0.98)} setup, producing poly(K) maps. This would reach d poly(K) including setup for the rank-K+1 recovery. It would still require the rank promise.

## Small checks

Run `python3 -B hitting_check.py` and `python3 -B hitting_boundary.py` in this directory. The latter checks the block independence and exact minimum losses 1, 3, 7 and 15 for q=4,8,16,32 with b=q/2. The small parameters n=5, m=2, q=4, Q=64, g=Z⁵+Z²+1 avoid a tower and satisfy the determinant degree condition. The replay tests every 3- and 4-dimensional subspace of five bits, every first seed, all contractions on every good first seed, repair of every one-dimensional loss, and a dual trim by a coordinate map followed by syndrome coverage for each 3-subspace. These tests cover the ingredients. The recursion and sign selection use the arguments above.

    r=3 spaces=155 good_s=9288 bad_s=632 pairs=594432 defective=231624 no_full=0 worst_deficit_sum=60/64 dual_trims=155
    r=4 spaces=31 good_s=1856 bad_s=128 pairs=118784 defective=78728 no_full=0 worst_deficit_sum=88/64 dual_trims=0
