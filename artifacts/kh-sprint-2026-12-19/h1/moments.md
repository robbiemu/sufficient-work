# Exact degree-two Gram constraints can miss a peak

Fix a sign Hadamard A of sufficiently large order d. Take one dense
all-ones input and λ=√(2 log(4d)). A probe transcript gives signs of
A. Allow the transcript to specify in full up to T rows and up to T
columns, and at most L further entries in each remaining row and each
remaining column, with

    T,L ≤ 10^(−4) √d.                                              (1)

The positions may depend on every earlier reply. For each proposed mask
s there exist unit real vectors v_ij, a unit vector e, and a row p with

    v_ij = A_ij e                             at every specified cell,
    Σ_j ⟨v_ij,v_kj⟩ = d δ_ik,     Σ_i ⟨v_ij,v_il⟩ = d δ_jl,
    |Σ_j s_j ⟨e,v_pj⟩| > λ√d.                                      (2)

Thus even the exact two Gram identities, exact unit squares and the
observations admit a degree-two positive semidefinite moment relaxation
with a violating first moment. In particular a degree-two sum-of-squares
certificate built from these equations cannot certify the peak of that
mask on the transcript. Indeed evaluate 1, each formal sign and each
quadratic monomial by 1, ⟨e,v_ij⟩ and the corresponding pairwise inner
product. This is positive on squares of affine forms and respects every
listed equation, including multiplication of a specified sign equation
by any affine polynomial. The violating square has second moment at
least the square of the displayed first moment. There is no claim of a
violating scalar sign completion. Arbitrary concentration of probes
outside these strips can violate (1).

## Removing the known strips

If s already violates the bound at A use v_ij=A_ij e everywhere.
Otherwise partition the rows into known R and remaining I and columns
into known C and remaining J, in that order. Write the corresponding
blocks as

    A = [ D   Vᵀ ]
        [ U    B ].

All vector entries outside I times J will be the actual signs times e.
Let Ω denote the remaining inspected cells in that rectangle and E the
isometric embedding of their coordinate space into matrices on I times
J by zero extension. Norms on arrays are Frobenius unless identified as
operator or maximum entry norms. Denote by P,Q the orthogonal projections
off the column spaces of U,V respectively. Use identity projections for
empty strips. The nonzero Gram matrices UᵀU=dI−DᵀD and VᵀV=dI−DDᵀ
have smallest eigenvalue at least d−T² since ‖D‖op≤T. Therefore

    (I−P)_ii, (I−Q)_jj ≤ 2T/d,

and the same absolute bound holds off the diagonal by Cauchy. Since
BV=−UDᵀ and BᵀU=−VD we have PB=BQ. Decompose

    B=M₀+PBQ,              M₀=(I−P)B(I−Q).

Then (PBQ)(PBQ)ᵀ=dP and (PBQ)ᵀ(PBQ)=dQ by orthogonality of A.
Also M₀M₀ᵀ=d(I−P)−UUᵀ, so ‖M₀‖op≤T and ‖M₀‖max≤2T²/d by the
two projection diagonal bounds.

## Interpolating the probes

Let S be the projection X↦PXQ on rectangular matrices and K=EᵀSE.
On any matrix Z supported in Ω the row and column degrees give
‖Z‖op≤L‖Z‖max by Cauchy. The expansion

    Z−PZQ=(I−P)Z+Z(I−Q)−(I−P)Z(I−Q)

shows that each of the three terms has maximum entry norm at most
(2TL/d) ‖Z‖max. Use the projection entry bounds for the first two
and their row and column Euclidean norms with ‖Z‖op for the third.
Thus I−K has induced infinity norm at most 6TL/d. K is symmetric
and positive definite, and the infinity and operator norms of K⁻¹
are at most two. Empty Ω simply omits all E terms.

Put Z=E K⁻¹ Eᵀ(B−M₀). Then ‖Z‖max≤3 and ‖Z‖op≤3L. The matrix

    M₁=M₀+PZQ

agrees with B on Ω, and elsewhere has entries bounded in absolute
value by 2T²/d+18TL/d. We will add a perturbation from the subspace
of matrices X=PXQ vanishing on Ω. Its orthogonal projector is

    Π = S−SE K⁻¹ EᵀS.

This formula follows by projecting off the independent columns of
SE inside the range of S. In particular 0≤S−Π≤2SEEᵀS.

For a free coordinate vector f, 1−⟨f,Sf⟩≤4T/d by the projection
entry bounds. Since Eᵀf=0, ‖EᵀSf‖²≤‖(I−S)f‖²≤4T/d. Consequently

    1−⟨f,Πf⟩ ≤ 12T/d.                                            (3)

For operators on rectangular matrices denote partial traces by
Tr_J W with entries Σ_j W_{ij,kj} on I, and Tr_I W analogously on J.
Since Tr_J S=(d−|C|−|R|)P and

    Tr_J(SEEᵀS) = P diag_i(Σ_{j:(i,j)∈Ω} Q_jj) P ≤ LP,

we have

    0≤dP−Tr_J Π≤(2T+2L)P,        0≤dQ−Tr_I Π≤(2T+2L)Q.             (4)

## Planting a large mean

Choose any p in I and let X=e_p s_Jᵀ, with e_p a coordinate vector
and s_J the restriction of the proposed mask. Since s passes at A,
every entry of Vᵀs_J has absolute value at most λ√d+T. Hence

    ‖(I−S)X‖² ≤ 2T + ‖(I−Q)s_J‖² ≤ 2T + 2T(λ+1)².

Here the last bound uses the smallest eigenvalue of VᵀV. Also
‖EᵀX‖²≤L, so ‖(I−Π)X‖²≤5‖(I−S)X‖²+4L=o(d) by the formula for Π.
In particular Y=ΠX satisfies ⟨X,Y⟩=‖Y‖²≥3d/4. On free cells
|Y_ij|≤1+√(12T) by (3), and Y vanishes on Ω.

Set τ=2λ/√d and take M=M₁±τY. Choose the sign to increase the absolute
value of the target sum, including its fixed strip terms. The result
has magnitude at least τ·3d/4>λ√d. Write M=M₀+N. We have

    N=PNQ,      ‖N‖op≤3L+2λ,
    max_{free} |M_ij| ≤ 2T²/d + 18TL/d + τ(1+√(12T)).

All terms involving λ in these bounds after division of the operator
bound by √d tend to zero. Because M−B is supported in the range of S,
the required first-moment inner products with the known strips are
unchanged. The remaining task is realizing a joint covariance.

## Exact positive covariance by successive corrections

We seek a positive semidefinite W supported on the range of Π with
the following three constraints

    diag W = (1−M_ij²)_{ij},    Tr_J W = dP−NNᵀ,    Tr_I W = dQ−NᵀN.

The last two are BBᵀ−MMᵀ and BᵀB−MᵀM by the decomposition above.
Call a triple (ξ,F,G) compatible when ξ is zero on Ω, its row and
column sums equal the diagonals of F and G respectively, and
F=PFP, G=QGQ are symmetric. The desired triple is compatible, and
so are the constraints produced by every symmetric matrix supported
on the range of Π. For any such triple measure its size by

    ρ=max(‖ξ‖max, ‖F‖op/d, ‖G‖op/d).

Start with W=Π. By (3), (4) and the bounds on M,N the residual is
of size at most 1/100 for all sufficiently large d under (1).
For a residual (ξ,F,G) use the trial correction

    Z = diag(ξ) + F_off ⊗ I_J/|J| + I_I ⊗ G_off/|I|,

where off means replacing diagonal entries by zero and the tensor
order is row then column. This Z meets all three residual constraints
before compression, and ‖Z‖op≤9ρ since |I|,|J|≥d/2.

Actually add ΠZΠ. On a free coordinate f the incurred diagonal error
is at most 2‖Z‖op √(12T/d) by (3). On Ω both prescribed residual
and added diagonal are zero. For the first marginal let U₀=P⊗I_J.
Since U₀≥Π, U₀−Π is an orthogonal projector. The first marginal of
U₀ZU₀ is PFP=F. For any unit x in row space, evaluate the difference
of this marginal and Tr_J(ΠZΠ) using f_j=x⊗e_j. Its magnitude is at
most

    ‖Z‖op (Σ_j ‖(U₀−Π)f_j‖²)^(1/2) (Σ_j ‖(U₀+Π)f_j‖²)^(1/2)
    ≤ 2 ‖Z‖op √((2T+2L)d),

by (4). The other marginal is identical with the axes exchanged.
After division by d for the marginals the new residual size is at
most half the old for all sufficiently large d. Compatibility is
preserved. Iterating gives a convergent sum of corrections with total
operator norm at most 18/100. Since all corrections are supported on
the range of Π, the limiting W is positive semidefinite and has the
desired constraints exactly.

Realize W as the Gram matrix of vectors orthogonal to e, indexed by
the bulk cells. Add M_ij e to each of them. On Ω the added residual
vectors are zero, and all bulk vectors have norm one. The marginal
identities supply both exact Gram equations on the bulk and the
first-moment identities already supplied all cross-strip equations.
This proves (2).

## Boundary

The argument makes three uses of a load bound. The known intersection
D must have norm below √d to control strip leverage, the compression
K must be invertible with tame norms, and the interpolated bulk means
must leave covariance slack. With Ω(√d) or more prescribed positions
per line, these features can fail even for a sparse overall transcript.
For instance a complementary row and column subspace of order-2^(2k)
Walsh gives a √d by √d all-positive rectangle with norm √d. Taking
these as the known strips makes the corresponding Gram inverse singular.
That failure alone supplies neither a certificate nor a selector.
