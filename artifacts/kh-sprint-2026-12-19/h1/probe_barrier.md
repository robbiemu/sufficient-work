# A low-dimensional span obstruction for paired probes

All vector spaces are binary. Let V have dimension K and use its standard dot product. A product (x+U) × (y+U^⊥) is called a paired coset. For fixed U there are 2^K such cosets partitioning V². The following barriers concern explicit forms for address lists in the hypothetical Walsh labels of the rank-K pivot test. There is no obstruction here to unrestricted lists of size $2^K$ times a polynomial in $K$. For related constructions of subspaces on which low-degree polynomials are constant see [Cohen and Tal](https://arxiv.org/abs/1404.0654). The proof here imposes orthogonality on the growing subspace.

## A simultaneous orthogonality lemma

Given p bilinear forms on an n-dimensional space, there is a subspace Z of dimension L on which every form vanishes identically, provided

    n ≥ (2p+1)L.

Indeed, given a j-dimensional such space with basis e_1,…,e_j, take prospective v in a complementary subspace of dimension n−j. For each form C impose C(e_i,v)=C(v,e_i)=0 for i=1,…,j and C(v,v)=0. The sum of degrees of the equations is at most 2p(j+1) < n−j when j<L. Zero is one common zero, so there is another one. For completeness, over the binary cube the product of 1+f for each equation f=0 is the indicator of a common zero. The product has degree below the number of variables. Each monomial misses a variable, so summing over the cube gives zero modulo two. This is the elementary binary Chevalley–Warning argument.

## Arbitrary linear parametrizations, with offsets

Suppose the probe addresses lie in the union over i=1,…,N of

    {(A_i z, B_i z)+c : z∈F₂^n, c∈C_i}

where the A_i and B_i map to V and the C_i are arbitrary finite offset lists in V². Write a,b for the dimensions of the two matrix spans and p for the dimension of the span of all cross-products A_iᵀ B_j. In particular p ≤ ab. No common factorization is needed beyond the common parameter space, and padding z with zero columns is allowed.

If n ≥ (2p+1)L, there exists U such that each fixed i,c hits at most 2^{n−L} paired cosets for U. We may prescribe dim U=r whenever aL≤r and bL≤K−r. Consequently the list misses a paired coset whenever

    2^{n−L} ∑_i |C_i| < 2^K.

To prove this, apply the lemma to a basis of the p cross-products. Put P=∑_i A_i Z and Q=∑_j B_j Z. We have P⊥Q and the two dimensions are at most aL and bL. Choose any U between P and Q^⊥, of the specified dimension when requested. For each i the map z↦(A_i z mod U,B_i z mod U^⊥) annihilates Z. Its image thus has size at most 2^{n−L}, unchanged by offset. The union bound proves the claim.

For n=K+O(log K), polynomial total offsets and a,b=(log K)^{O(1)}, one can take L=O(log K) large enough and r=⌊K/2⌋ for all sufficiently large K. This rules out affine parametrizations of the K-bit lists whose matrix entries depend on O(log K) seed bits through bounded-degree polynomials. It permits arbitrary offsets, either graph orientation and arbitrary seed-dependent corrections with only polynomially many possible values per seed. It includes a fixed number of products of matrices affine in the seed. A pair of independently relabeled bases or a seed-dependent inverse need not have low span.

If anchors and even arbitrary lists of R exceptional rows and S exceptional columns must be avoided, add R·2^r+S·2^{K−r} to the left side of the strict inequality. A fixed row determines just one row coset and leaves 2^r choices of column coset. A fixed column works dually. For polynomial R,S at the balanced dimension this is negligible. For K≥4 and 2≤r≤K−2 a switched rectangle avoiding the Walsh anchor row and column and the K pivot rows and columns preserves those entries. Its dephased binary rank is K+1, since each added indicator lies outside the corresponding linear Walsh code by its nonzero weight below 2^{K−1}. Thus the restricted address lists cannot certify exact reconstruction on the unchanged Walsh transcript.

## One-sided polynomial graphs

Suppose instead the addresses lie in a union of graphs (x,F_i(x)+c), where c ranges over a set C_i of offsets in V. Let all F_i be binary vector-valued polynomials of degree at most s≥1, and let q bound the dimension of their span modulo constant functions. Let

    D(j,s)=∑_{h=0}^{min(j,s)} binom(j,h).

If for all j=0,…,L−1

    K−j > q [s j D(j,s−1) + (s+1)D(j,s)],

there exists an L-dimensional U for which all graph addresses with x∈x₀+U lie in at most ∑_i |C_i| column cosets modulo U^⊥. Here x₀ is any fixed point. In particular a paired coset is missed if ∑_i|C_i| < 2^L.

Subtract the value at x₀ and translate the input by x₀. It suffices to build U with F(U)⊆U^⊥ for each of q representative functions F satisfying F(0)=0. Suppose this holds on a j-dimensional U with basis e_i. For w=∑ t_i e_i and v in a complement of U, expand the following functions of t in squarefree monomials, and impose that all coefficients vanish for each F.

    e_i·(F(w+v)+F(w))       for each i
    v·F(w)
    v·(F(w+v)+F(w)).

The first equations have t-degree at most s−1 and degree in v at most s. The last two groups can be accounted for together. At each t-monomial there is a linear condition from v·F(w), plus possibly a condition of v-degree at most s+1−h for t-degree h≤s−1. At h=0 the first of these is identically zero. At h≥1 the sum of degrees is at most s+1. Thus the total degree bound displayed above holds. All conditions hold at v=0, so the binary counting argument gives a nonzero v. They say exactly that F(U+⟨v⟩) is perpendicular to U+⟨v⟩. This proves the claim by induction.

For fixed s the degree bound grows as O_s(q(j+1)^s). In particular any jointly bounded-degree polynomial in a K-bit row label and O(log K) seed bits fails as a graph list even with arbitrary seed-dependent offsets, as the span bound q is polylogarithmic in K. This last statement concerns one orientation only. To avoid the zero row and binary basis labels choose x₀ with first two bits one and conduct the construction inside the subspace with first two bits zero, subtracting two from the dimension budget. For K+1 exceptional columns increase ∑_i |C_i| by K+1 in the final counting inequality.

## Scope

These are structural restrictions. The address generator may use arbitrary nonlinearities, high-span matrices or non-graph sets in the original hitting problem. Missing a paired coset obstructs certifying the unchanged Walsh table under a rank-K+1 promise, and by itself does not show a sign mask would violate the target on the other completion.

## Consequences for selecting only a mask

The restrictions above can also obstruct the mask, without requiring
exact recovery. They apply to the **whole charged transcript** on the
specified bank, even if the algorithm made its choices adaptively.
Work in physical Walsh labels. Write $d=2^K$.

* For the linear parametrizations use the single [cubic graph input](sidon.md).
  Take $r=\lfloor K/2\rfloor$ and $L=C\lceil\log_2 K\rceil$.
  If $a,b=K^{o(1)}$, $n=K+O(\log K)$ and there are polynomially many
  offsets counted with multiplicity across the list, the hypotheses
  hold for large $K$. Take the constant $C$ large enough in terms of
  those polynomials. The covered fraction is then $o(1)$, even adding
  any polynomial number of entire rows and columns. This contradicts the
  necessary $1/72$ fraction on that input.
* For the one-sided polynomial graphs use the [Moore bank](moore.md)
  with one level of trimming. Assume the sum of the offset counts over the list is polynomial in
  $K$. Allow polynomially many extra whole columns and rows. For $E$
  exceptional rows choose a prefix of $\lceil\log_2(E+1)\rceil$
  bits missing from those rows. Take $x_0$ with that prefix and work in
  the subspace zero on those bits. This costs $O(\log K)$ dimensions. Take
  $L=C\lceil\log_2 K\rceil$ with $C$ sufficiently large.
  If the seed has $O(\log K)$ bits and joint degree in seed and row is
  $s=o(\log K)$, then $q$ and $D(L,s)$ are $K^{o(1)}$ by
  $\sum_{j\le s}\binom nj\le(en/s)^s$ for $1\le s\le n$
  (use $2^n$ when $s>n$). Thus the induction works. For the resulting
  $R=x_0+U$ only a vanishing fraction of the $2^L$ column cosets are
  covered. The one-level surplus in [the construction](hitting.md) is
  at most $3L/m_0+4m_0+3$, $m_0=\lceil\log_2(4K+2)\rceil$, hence at
  most $L/2$ for large $C,K$. The Moore bank forces missed fraction at
  most $\lambda 2^{-L/4}=o(1)$ since its size is polynomial in $K$.
  This contradicts the address restriction.

The linear parametrization case also permits degree $o(\log K)$
dependence of matrix entries on $O(\log K)$ seed bits by the same
monomial count. Arbitrary graph generators, arbitrary pivot searches
and unstructured adaptive probes remain outside these deductions.
Run `python3 -B probe_barrier.py` for small linear examples in dimensions
6, 10, 15 and 18 and a quadratic example in dimension 12. These test
the quotient obstructions, without executing the banks.
