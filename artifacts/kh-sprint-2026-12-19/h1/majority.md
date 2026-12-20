# What an accurate majority table can certify for selection

This tests a shortcut to [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in the [adaptive decision tree](cofactors.md#the-adaptive-tree). A sign Hadamard B has BBᵀ=dI. Its normalized form is B/√d. We use the equivalent unnormalized target

    ‖B diag(s) x_i‖_∞ ≤ λ ‖x_i‖₂,    λ=√(2 log(4md)),

with natural logarithms. A candidate set here is an arbitrary promised subfamily and its marginal probabilities are uniform over distinct members. Neither construction asserts that this family is the whole set of unrestricted Hadamards extending a raw-table transcript. No lower bound on the number of probes follows. Instead the examples test whether accurate predictions alone, without further probes, suffice to certify a common mask on such a set.

## A sufficient condition using a single candidate

For two sign Hadamards A,B put D=(A−B)/2, r=dist(A,B)/d. Then D Aᵀ=−B Dᵀ, since both sides equal (dI−B Aᵀ)/2. For every row i,

    Σ_j |(D Aᵀ)_ij| ≤ Σ_j Σ_k |D_jk| = rd.

The matrix B Aᵀ/d = I−2 D Aᵀ/d thus has every absolute row sum at most 1+2r. Consequently, simultaneously for all vectors v,

    ‖B v‖_∞ ≤ (1+2r) ‖A v‖_∞.                                          (1)

In particular a signing at A with peak at most λ‖x_i‖₂/(1+2r) in each bank row works for every Hadamard at distance at most rd. Here the center must itself be Hadamard. If the only common center known is an arbitrary sign table, any candidate in its rd-ball may serve as a Hadamard center at doubled radius.

For a single all-ones input, Spencer's square-matrix discrepancy theorem gives ‖A s‖_∞≤6√d (see also the stronger [Reis and Song bound](https://arxiv.org/pdf/2609.34471)). Thus all centers admit a common signing over radius c d √log d for an absolute c>0 and all sufficiently large d. This is an existence claim when the center is an arbitrary table of Hadamard signs. For the Walsh center with d=4^h the mask (1,1,1,−1)^{⊗h} has exactly √d peak since the order-four transform takes the four signs to twice themselves. It works up to radius (λ−1)d/2 and takes O(d) work to generate recursively.

## Sparse input. Minimum-distance changes can destroy every common mask

Take d=2^k with k≥8 and A the ordinary character table of the binary k-dimensional vector space, A[a,y]=(−1)^(a·y). Split columns into halves y=(b,z), with b a bit and z a (k−1)-bit vector. Take x to be one on

    (b,z),    b∈{0,1},    z∈{0,e₁,...,e_(k−2)},

and zero elsewhere. Its support size t=2(k−1) satisfies t>2 log(4d), already at k=8 and with strictly larger slope thereafter.

Choose a half b and an affine bit g(z)=c+u·z with the last of the k−1 coefficients of u fixed to one. Set

    V={(b,z):g(z)=1},    L=span{(1,0),(0,u)}.

Choose any row coset R of L and negate R × V in A. This is a sign Hadamard because V is a coset of L^⊥. For any pair of rows on opposite sides of R, their difference is outside L, so the product character sums to zero over V. All pairs on the same side retain their products. Here |R|=4 and |V|=d/4, so the distance from A is exactly d, the minimum possible for distinct sign Hadamards.

Every choice gives a distinct table. The difference support identifies the half, the truth set of g and hence g itself, and the coset R. There are 2·2^(k−1)·(d/4)=d²/4 choices. Under the uniform distribution every cell disagrees with A with probability exactly

    (1/2) (1/2) (4/d) = 1/d.

Indeed first the half must be selected, then the uniform constant bit gives V membership probability 1/2, and conditional on g the row coset is uniform. The maximum minority probability cannot be smaller if all candidates are distinct from a Hadamard majority table, since every such table has at least d changed cells. One may also adjoin A as an extra candidate to lower all probabilities slightly.

For any proposed mask s, leave half 1 unchanged. Its k−1 active signs are fit by one row a of A, since the first coordinate of a supplies the constant affine bit on half 1 and the next k−2 coordinates fit the remaining differences from that constant. In half 0 prescribe g on zero and the k−2 unit vectors so that A[a,(0,z)] (−1)^g(z) equals s_(0,z) there. These are exactly the freely specifiable affine values independent of the fixed last coefficient. Take R containing a. In this completion row a matches the mask on all t active coordinates. Its unnormalized peak is at least t>λ√t.

At d=256 there are 14 active entries, 16,384 alternatives and minority probability 1/256. The violating peak 14 exceeds √(28 log(1024)). Reading all 14 active columns would resolve this example for selection. The point is that even perfectly uniform, minimal prediction error leaves no common mask.

## Dense input. A fourth-moment construction at radius O(d log d)

Let d=2^k≥64 and A be the same character table. Use x identically one, m=1, and let g be the least power of two at least 4λ², so g≤d and g<8λ². Put a=d/g. For each linear subspace U of size a, choose any row coset R of U^⊥ and any nonempty subset F of the g column cosets of U. Negate all cells on R times the union of F. Each coset change preserves orthogonality by character cancellation as above, and disjoint column changes can be combined. Include A itself. Every candidate has distance at most gd.

All nonempty changes are distinct. Their row support recovers R and hence U from its direction, and their column support recovers F. Conditional on a nonempty change and on U, the coset R is uniform and F is uniform over all nonempty subsets, independently. Therefore every cell has the same minority probability, at most g/d=O(log d/d). In fact conditional on a change the disagreement probability is (g/d) 2^(g−1)/(2^g−1). When g=d, including A makes this probability exactly 1/2. For large d the majority is strictly A.

Fix any s. If ‖A s‖_∞>λ√d we already have a violation. Otherwise choose U uniformly, choose a uniform coset C of U and an independent uniform row ξ. Define X=Σ_(y∈C) s_y A[ξ,y]. Character orthogonality gives E X²=a. For the fourth moment only ordered quadruples with binary sum zero survive. The repeated-point ones have total contribution 3a²−2a. Every distinct-point quadruple is determined by its first three distinct points, and the fourth then belongs to their affine span. Its probability of being in C is

    a(a−1)(a−2)/(d(d−1)(d−2)) ≤ (a/d)³

by transitivity on ordered triples of distinct binary points. This also holds for a=1,2. Over the whole space the signed sum of distinct-point quadruples of binary sum zero is

    d^(−1) Σ_ξ (A s)_ξ⁴ − (3d²−2d) ≤ λ² d²,

by the assumed peak and Σ_ξ (A s)_ξ²=d². It follows that

    E X⁴ ≤ 3a² + (a/d)³ λ² d² = a²(3+λ²/g).

Interpolation between first, second and fourth moments gives E|X|≥(E X²)^(3/2)/(E X⁴)^(1/2). Averaging over U and ξ, the sum of the absolute values of the g coset contributions therefore has expectation at least

    g E|X| ≥ √(g d)/√(3+λ²/g) > λ√d.

Choose U and ξ attaining at least this value. On the row coset containing ξ, negate exactly the column cosets with negative contribution in row ξ. This produces the violating peak. If there is no negative contribution the original table suffices.

The single dense input thus admits a robust radius Ω(d √log d) at every center by (1), but already the specified Walsh family at radius O(d log d) defeats every common mask. Both examples have near-linear adaptive identification trees by [local counting](cofactors.md) with unrestricted computation. A genuine adaptive lower bound must handle probes that locate the remaining exceptional rows. A stronger positive argument could instead try to show that a particular adaptive algorithm leaves a more restricted geometry than these arbitrary promised subfamilies do.
