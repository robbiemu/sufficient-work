# Sparse row certificates after a transcript

Here is a sufficient certificate for a *specific* completed sign
Hadamard A of order d. Reorder its rows as A₁,...,A_d. Suppose for
each i some real row x_i is supported on the inspected columns of that
row and has

    ⟨x_i,A_j⟩ = 0  for all j>i,           ⟨x_i,A_i⟩ ≠ 0.                 (1)

Thus X Aᵀ is lower triangular with nonzero diagonal for X having
rows x_i. The order and coefficients can depend on the completion.
Constructing the certificate is another question.

Even the vector relaxation of moments.md then forces every cell to
equal its true sign times the common unit vector e. Induct on i.
Write x_i as a linear combination of A_j for j≤i with nonzero
coefficient at i. Earlier rows are known by induction, so the vector
Gram equations give Σ_y A_jy ⟨e,v_iy⟩=0 for each j<i. On the support
of x_i the actual entries are inspected. Thus

    Σ_y x_iy ⟨e,v_iy⟩ = ⟨x_i,A_i⟩,

which by the expansion implies Σ_y A_iy ⟨e,v_iy⟩=d. Every summand
is at most one by the unit norms. Equality forces every vector in
row i to have the required value.

## The cost of such a certificate

Let n_i be the number of nonzero entries in x_i. Orthogonal projection
onto the span of the first i rows has diagonal entries i/d. Thus
each coordinate of x_i has magnitude at most √(i/d) ‖x_i‖₂. Summing
squares over its support gives n_i≥d/i, hence Ω(d log d) observations.

If one can scale each row independently so all its nonzero entries
are integers of magnitude at most B then

    ∏_i B n_i ≥ ∏_i |⟨x_i,A_i⟩| = |det X| d^(d/2) ≥ d^(d/2),

using the scaled rows on the right. They give an invertible integer
matrix. The arithmetic and geometric mean bound yields

    Σ_i n_i ≥ d^(3/2)/B.

This covers sign or zero coefficients at B=1. Arbitrary real
coefficients may be replaced by rational ones by solving the rational
linear system with the diagonal inner product normalized to one.
The integer magnitudes after clearing denominators can be large.
The determinant argument does not give a superlinear power lower
bound for every such certificate.

## Exact optimum for affine Walsh witnesses

Take d=2^k and A[u,y]=(−1)^(u·y). For any ordering u₁,...,u_d suppose
each witness is a nonzero scalar multiple of its own row restricted
to an affine column space C_i=z_i+L_i. Its inner products with Walsh
rows are nonzero exactly at the points of

    F_i = u_i + L_i^⊥.

This follows by summing the product character over C_i. Thus (1)
forces F_i to consist of points observed through position i, including
u_i. With r_i=dim F_i one pays n_i=2^(k−r_i).

Fix an integer a between one and k. Over the binary field, evaluate
all squarefree polynomials of degree less than a on the frequency
labels. Their dimension is Σ_{j<a} binom(k,j). Indeed the full list
of squarefree monomials restricted to all binary vectors is invertible,
by ordering subsets by size and using the triangular containment
matrix. On any affine flat of dimension at least a, each such
polynomial sums to zero modulo two. In affine coordinates substitution
preserves the degree bound after replacing positive powers by first
powers, and each monomial misses at least one free bit.

Consequently whenever r_i≥a, evaluation on u_i is in the span of the
earlier evaluations, using the sum on F_i. All the required rank must
come from positions with r_i<a. So

    #{i : r_i<a} ≥ Σ_{j<a} binom(k,j).

Use 2^(k−r)=1+Σ_{a=r+1}^k 2^(k−a). Summing the last inequalities
with these weights gives

    Σ_i n_i ≥ Σ_{j=0}^k binom(k,j) 2^(k−j) = 3^k.

To attain equality order rows by increasing support size and for row
supported on S inspect exactly the columns satisfying y_j=1 for every
j in S. The corresponding frequency flat consists of the subsets of
S, which occur earlier except for S itself. The restricted Walsh row
is constant on these columns, so the all-ones value there is also a
valid witness after rescaling. At order four the counts are 4,2,2,1.

The 3^k bound is for these affine witnesses, and the determinant bound
is for integer coefficients after scaling. Neither bound extends by
this argument to arbitrary degree-two certificates or to a selector
which needs only a valid mask. In particular an adaptive Walsh learner
with a Walsh promise may use far fewer reads.
