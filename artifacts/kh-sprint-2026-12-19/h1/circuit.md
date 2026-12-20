# Selection from a supplied linear transform circuit

This variant of [the scan argument](scan.md) and its [power-sum algorithm](powers.md) addresses the [H1 representation question](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). It applies to a supplied fast linear circuit even if its wiring has none of the symmetries used in the [Walsh construction](../../../records/73193263-8646-4757-b4e3-57aab9e79b51.md).

## Statement

Let A be any d by d sign matrix, H=A/√d, and let a fixed bank have m≥1 real rows x_i. A representation is a linear straight-line circuit for A or H, with real scalar constants, ordinary input and output lists, and gates computing sums of scalar multiples of previous signals. Its size S charges reading the whole representation, gates, all wire incidences and outputs. Pay P additional operations for producing any matrix-dependent data or constants needed to obtain the circuit. The model otherwise agrees with scan.md, including exact real arithmetic on large integers. No compact circuit or fast compiler for all sign Hadamards is assumed.

There is a deterministic algorithm that chooses one sign per input coordinate, shared over the bank, with

    ‖H diag(s)x_i‖∞ ≤ ‖x_i‖₂ √(2 log(4md)/d)

for every row. The charge for the mask is

    O(P+(S+md) polylog(4md)).

Returning the exact transformed rows as well and checking their peaks directly adds O(m(S+d)) operations. Thus a supplied circuit of size Õ(d) with setup Õ(md) meets both the time and peak requirements in that representation. A circuit of size Õ(md) still suffices for selection and a separate rounded-input check described below. The conclusions use no tree decomposition, transpose-symmetry or orthogonality of A. Character embeddings and recursive butterflies are examples of fast linear circuits, and their specialized proofs can use much smaller registers.

More generally, for mask selection a supplied routine evaluating Aᵀ on arbitrary real register inputs at cost T per call suffices, with S replaced by T and all setup paid. A routine for Hᵀ can simply be rescaled. This includes the obligation to handle the large numbers appearing below exactly. A forward black box without its linear circuit is not assumed to provide transposed products.

## The only matrix-dependent codes

In the notation of powers.md, the scan argument uses P⁰_{pj}=1 and P¹_{pj}=A_{pj}. The costly direct step is to generate all their column codes. For a power-sum query let b be the least power of two ≥d, V the integer phase denominator and Z the integer encoding base. Let L_b be the actual Gaussian-integer linear transformation implemented by the forward approximate Fourier circuit on numerators, including the factors of V on each of its log₂ b stages. Thus for a real integer input v its output is V^{log₂ b} times the approximate forward Fourier transform in powers.md. Its twiddles are **the very same generated integers**. Form

    z=(1,Z,...,Z^{b−1})ᵀ,       g=first d entries of L_bᵀ z .

We use the algebraic transpose over complex numbers, with no conjugation. The restriction to d entries is the transpose of zero padding. The definition of a column code gives the exact identities

    Pcode⁰_j=Σ_{p=1}^d g_p,      Pcode¹_j=(Aᵀ g)_j.

In particular, the common subset signs in the power-sum query are applied later to the column codes. They need not enter the circuit.

To compute g explicitly, use the same radix-two recursion as in powers_check.py. At a node of length 2h, after the two child transforms, the forward integer butterfly forms

    v_j=V l_j + w_j r_j,       v_{j+h}=V l_j − w_j r_j

where w_j is the generated Gaussian-integer numerator of the forward twiddle, including the negative phase sign. Its transpose maps input coefficients z_j,z_{j+h} to

    V(z_j+z_{j+h}),      w_j(z_j−z_{j+h}).

Transpose the two child transforms recursively on these respective lists and interleave the two results in input order. Length one is the identity. Expanding the bilinear dot product of a coefficient vector with the forward butterfly proves the rule. All of L_bᵀ z takes O(b log(2b)) scalar operations on pairs of reals. No extra accuracy lemma is needed, since this reproduces the same column codes entry for entry.

Reverse a supplied linear transform circuit by placing the output weights on its output signals and accumulating a contribution a·y onto each predecessor whose edge has scalar coefficient a and whose successor has current reverse weight y. Visit gates in reverse topological order. Initialize all other weights to zero, add repeated uses and include wires that connect inputs directly to outputs. Substituting each linear expression once into the output dot product proves that the final input weights are the transpose product. Reading and preparing this reversal and applying it each cost O(S+d). Use two real applications, to the real and imaginary parts of g. If the circuit evaluates H, rescale the product by √d. In particular, transposition does not require independently recovering the d columns of A.

Everything else in powers.md now takes O(md polylog(4md)) operations per common subset query. The X column transforms have total length O(md), phase construction costs O((m+d) polylog(4md)), and the power table, list arithmetic, exact coefficient recovery, cyclic folding and inverse transforms have no d² term. The transposed Fourier computation and the packed integer inputs and outputs fit O(md polylog(4md)) bits per integer register by the same degree and coefficient bounds, allowing an additional O(log b log V) for the intermediate stages. Arbitrary supplied circuit internals may use real constants or have greater intermediate growth. The operation bound is for exact real registers and gives no bit bound on those internals.

The rest of scan.md makes only polylog(4md) such common queries and O(md polylog(4md)) other operations, including its projection of derivative numerators onto the two signs of A_{pj}. To be explicit, if the two rounded numerators for a row, orientation and input position are k_+,k_−, its column expression uses U=k_++k_−, V'=k_+−k_− and denominator 2QC. This is a choice between two precomputed integers evaluated algebraically via A, with no read of a missing individual sign. Reproducing the codes reproduces the integer power sums, all subsequent decisions under identical tie rules and the shared output mask. At no stage is a d by d sign table required unless producing the input representation itself needs one.

## Checking the result

For an explicit circuit, the straightforward check applies it in the forward direction once per signed original row, rescales when needed and compares every coordinate against the stated bound. This returns the actual transforms. No rounding is involved in that check.

An alternative if one has only transposed products is to certify the returned mask on the original rows using one more degree-one query. The scan proof gives the stronger strict bound, for normalized nonzero u_i and z_ip=Σ_j A_pj s_j u_ij,

    exp(λ|z_ip|) < (3/4)exp(λ²),    λ=√(2 log(4md)).

This follows from M=2md and each final W<1.5. Hence |z_ip|<λ−log(4/3)/λ. Round each u_ij toward zero to a multiple of 1/Q' using Q'=ceil(32d(1+λ)). The rounded signed sums z'_ip are exact rational numbers obtained by a fresh power-sum call with one block, k=1, X⁰=0, X¹ the integer numerators, and the list entries s_j. Duplicate the bank across the orientation labels if necessary. Rounding and the query are within the selection bound. Check

    |z'_ip|+d/Q' ≤ λ

at every cell. This directly certifies the exact original sums by the triangle inequality. It succeeds because 2d/Q'≤1/(16(1+λ))<log(4/3)/λ. Zero rows pass directly. This separate check gives enclosures of the output coordinates. An exact transform takes separate work. It also applies to a dense scan with the corresponding O((d²+md) polylog(4md)) cost.

## Boundary and test

Rounding the twiddles can break the symmetry of the exact Fourier matrix. With denominator 100003 and length eight, the construction of powers_check.py applied to the basis vector at zero-based index 1 has integer numerator (−30001800027,−1000090002700027) in output 2. The transposed construction on that vector gives (0,−1000090002700027) in output 2. Reusing the forward circuit in place of its transpose would change a code. The example tests the distinction between two rounded linear maps at small denominator.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/circuit_check.py` from the repository root. The test uses the existing powers_check.py utilities, a signed and permuted Walsh circuit, a Paley order-12 matrix and an arbitrary sign example of order five. It checks the transpose-generated column codes against independent column-by-column transforms, recovered signed integer power sums against direct sums, and forward application on rational inputs. The latter two non-Walsh circuits are written densely to check correctness. The test does not execute the entire sign walk or claim practical savings.

A raw scalar-input algorithm for all Hadamards still needs a charged means to obtain these products or the codes themselves. For example, one can construct a dense circuit after reading d² entries, but its size and setup recover only the scan milestone. The theorem supplies no universal near-linear compiler, and makes no claim about quantized layer error.
