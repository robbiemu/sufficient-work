# Every row group needs nearly all its paired cells

Work in G=F₂^K, d=2^K. The supplied sign-table Hadamard has binary rank at most K+1 after dephasing. Let P consist of the addresses of **all** probes of a deterministic H1 selector on the Walsh table W[x,y]=(−1)^(x·y) and the explicit bank below. Add both coordinate axes if dephased inputs are required. Set λ=√(2 ln(4md)) for the bank's actual row count m. For a subspace U≤G of dimension r write h=2^r and V=U^⊥. Let w_R count the column cosets D∈G/V with P disjoint from R×D, for R∈G/U.

* There is one explicit bank with m≤K²+1 giving w_R≤λ√(d/2) for every r<K and every R.
* For each fixed positive integer B there is one explicit bank with m=poly_B(K) giving, simultaneously at every r,R,

      w_R ≤ λ√h · 2^{O_B(r/(log K)^B + log K)}.                       (1)

  Thus w_R≤h^(1/2+o(1)) whenever r/log K→∞. The bank and the resulting Walsh simulation, assuming a near-linear selector, cost d poly_B(K). No affine structure of the probes is assumed.

This is a necessary coverage condition. A near-linear construction hitting every paired flat would meet it, but (1) does not supply such a construction. Simple aggregate coverage alone follows already by projecting a small-bias list on 2K bits. A list with bias ε/√d of size O(K²d/ε²) from [AGHP](https://www.wisdom.weizmann.ac.il/~oded/p_aghp.html) misses ≤ε² fraction on every K-bit quotient by Parseval. This controls the average over R and permits some R to be missed entirely when there are many row groups.

## From switches to a parity test

A sign mask s returned on the Walsh transcript must work after negating any subset of the missed cells in a fixed R. These switches add rank at most one in bits. Rows on opposite sides of R have difference outside U and hence zero product sum on each changed D, so the result is Hadamard. All probes agree, the axes remain intact if imposed, and determinism preserves the transcript. For every bank row b and x∈R this implies

    Σ_(missed D) |Σ_(y∈D) b(y) s_y W[x,y]| ≤ λ ‖b‖₂,                  (2)

because the free sums can all be aligned with the retained sum. This uses the switches of probes.md and majority.md.

Suppose a binary subspace L≤G meets every D and has dimension r+j. Intersections L∩D are translates of the same j-space J=L∩V. A bank of at most K binary rows supported on L gives

    w_R ≤ λ √(2^(r+j−1))   if j≥1,     w_R ≤ λ√h   if j=0.          (3)

For j=0 use 1_L. For j≥1 identify G linearly with F_(2^K). Use the K binary coordinates of z^(2^j−1) on z∈L and zero elsewhere, complementing a coordinate inside L if it occupies more than half of L. On every translate z₀+J, for any binary basis v₁,…,v_j of J,

    Σ_(z∈z₀+J) z^(2^j−1) = det(v_i^(2^a))_(0≤a<j,1≤i≤j) ≠ 0.

Indeed write z=z₀+Σ_i e_i v_i and expand the product of the j powers z^(2^a). Summation over the binary e_i kills all terms missing a variable. Each surviving term takes every variable once, so the binary-field sum is the determinant. A nonzero row relation would produce a nonzero linearized polynomial of degree at most 2^(j−1) vanishing on all 2^j points of J. See also [the Moore determinant](https://mathworld.wolfram.com/MooreDeterminant.html). The determinant does not depend on the offset, so **one coordinate works on every D** for this U. Complementing preserves parity on an even-size intersection. For that row all inner sums in (2) are odd integers regardless of s and x, proving (3).

Taking L=G and all 1≤j≤K gives the first assertion. Include 1_G for r=K, giving w_R≤λ√d there, or use the axes to get zero. No field advice is needed. Enumerate degree-K monic binary polynomials, testing gcd with X^(2^i)−X for 1≤i≤⌊K/2⌋ via modular squaring. Any reducible polynomial has a factor of degree i≤K/2 dividing the corresponding test polynomial, and no degree-K irreducible has a root in such a smaller field. There are d candidates. Repeated field squaring, basis changes and bank construction all cost d poly(K).

## Cutting the support by a rank condenser

It suffices to list poly_B(K) binary linear maps E:G→F₂^(r+c), some one injective on each r-space U, where c=O_B(r/(log K)^B+log K). For every listed map of rank at least r take L=im Eᵀ, j=dim L−r, and include the preceding bank on L. For a good E we have L^⊥∩U=0, hence L+V=G. Apply (3) with j≤c. Repeat for all r, using L={0} at r=0.

Here is the precise partial trim needed from hitting.md. Let m₀=⌈log₂(4K+2)⌉ distinct from bank size m. That note's raw maps for target t have ≤3t+3m₀ rows, and its contracted and repaired family has t+O(t/m₀+m₀) rows. Both are polynomial-size, polynomial-time lists injective somewhere on every t-space, in any ambient dimension ≤2K. The second family gives B=1. Use identity if the stated row target exceeds the ambient dimension.

For the induction step, apply a B-level map A at rank r, padded to r+c₀ rows, c₀=O_B(r/m₀^B+m₀), taking identity if needed so r+c₀≤K. If c₀=0 stop. Fix a good A for U and write W=AU. Apply the one-level contracted and repaired family at target c₀ in dimension r+c₀, getting maps F with ≤c₀+c₁ rows, c₁=O(c₀/m₀+m₀). Some F is injective on W^⊥. Let R₀ have rows a basis of ker F. Then R₀ restricted to W has full row rank because ker F∩W^⊥=0. Its rank is r+c₀−rank F≥r−c₁. Discard choices with rank F<c₀. Append to R₀ A an independent raw map on the original ambient space of target c₁ to repair the kernel in U. One choice is injective there by extending to a c₁-space, or just use identity when c₁ exceeds the ambient dimension. The combined map is injective on U and has ≤r+3c₁+3m₀ rows. Padding or choosing identity gives the stated overhead at level B+1. All choices are listed without knowing U, and B fixed keeps the work polynomial in K.

## Why the square-root term matters

Consider any particular R and U where h column groups each contain exactly one active coordinate of a binary input. Each missed term has absolute size exactly one. If the retained signs at a target sum to zero, its worst peak under these switches is w_R. Thus (2) alone permits up to ⌊λ√h⌋ misses on that target, even when the support is a perfect transversal. More constraints or a different argument would be needed to infer exact hitting.

## Simultaneous targets in one row group

For the odd-intersection row there is a useful sharpening of (2).
At a fixed representative write the signed inner sums as $X_D$. As
the representative changes over $R$, the terms acquire the characters
of $G/V$. Free signs can be chosen for each proposed target. The
maximum over both targets and completions is exactly
$$
 \sum_{\rm missed}|X_D|+\max_{u\in U}
 \left|\sum_{\rm hit} X_D\chi_D(u)\right|.
$$
By Parseval the second term is at least the square root of the sum
of squares of the retained terms. Since every term is odd, this forces
$w_R+\sqrt{h-w_R}\le\lambda\|b\|_2$. A single balanced choice of target
does not imply success throughout the group.

For example let $h=N^2$, $N$ a power of two, and put one active coordinate
on a transversal for each $D$, indexed by two binary labels $(a,b')$
of size $N$ each. Give them signs $(-1)^{a\cdot b'}$ at a representative
of the target group. Leave the $j$ slabs $a\in A$ unobserved where
$|A|=j<N$. At frequency $(u,v)$ the retained sum is
$N(-1)^{u\cdot v}\mathbf1_{v\notin A}$, by summing over $b'$ first.
Thus $jN$ missing terms give worst peak $(j+1)N$ over these switches.
At $d=1024,h=256$ take the active transversal $256+[0,255]$,
$R=512+[0,255]$, low bits for the two labels and $A=\{1,\dots,j\}$.
The unchanged rows have peak 16. At the one-row threshold 65.2587, 48
misses pass and 64 fail. This example concerns a single transversal and
this switch family. It does not assert feasibility across the whole bank.

Run `python3 -B moore_check.py` here. The replay also checks 2,758 cosets,
57,972 admissible support pairs and the single-target boundary above.
