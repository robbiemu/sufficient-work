# Exact near-linear selection from the disclosed recursion of the batch obstruction

The weighted comparison from [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) uses the unnormalized [Walsh moment convention](../../../records/852b8a05-807e-4fe6-af7b-530d90115d07.md). The representation below includes witnesses for the [batch bound](rounds.md) and the [known-tree construction](hidden.md).

**Claim.** All witness matrices needed by the adversary in [the averaged-switch proof](rounds.md) have a recursive sign-matrix description of size O(n(1+log n)) words. With that description supplied, deterministic selection, application to all m rows, and checking the simultaneous peak bound take O(mn(1+log n)) exact-real and word operations. This includes reading all permutations and preparing the node schedules. It gives no bound on converting an arbitrary dense matrix to such a description.

## Representation and stronger induction claim

Start with the sign Walsh matrix of order two, optionally order one, and allow explicit row or column permutations and sign changes by decorating each node. Use one set of such decorations per node. An internal node of size n=RC, R,C≥2, has a single outer matrix F of size C and C inner matrices B_c of size R, all described recursively. Before decorations its entries are

    A_{(a,b),(c,j)} = F_{b,c} B_c(a,j).

A separate arbitrary permutation σ_c of a in each B_c is just its row decoration. Distinct c give orthogonal columns by the F sum and equal c by the appropriate inner orthogonality. This representation is specific to the class constructed here. No general Hadamard decomposition is assumed.

The property needed at every node uses arbitrary real inputs u_ij, arbitrary nonnegative weights W_it on *individual output cells* and a common temperature λ>0. Produce one shared sign vector s, compute z_it=Σ_j A_tj s_j u_ij, and guarantee

    Σ_{i,t} W_it cosh(λ z_it)
      ≤ Σ_{i,t} W_it ∏_j cosh(λ u_ij).                                  (1)

No inner normalization is performed. For order two try the two relative signs. At every output cell the mean of the two coshes is the product in (1), so taking the smaller weighted total works. Choose the positive sign on a tie. Order one is equality. Permuting outputs permutes weights, output sign changes preserve even costs, and input permutations and sign changes can be absorbed into the coordinates and returned mask. Always return the actual decorated transforms.

## Composition, work and peak

For each inner block c write D_ic=∏_j cosh(λ u_{icj}). Let y_iac denote the transforms returned by already processed inner blocks. Just before block c use its selector with weights

    V_ia = (Σ_b W_iab) ∏_{p<c} cosh(λ y_iap) ∏_{p>c} D_ip.

By (1) the potential replacing the factor D_ic by cosh(λ y_iac) in the sum over (i,a) with the other factors fixed does not increase. Once all c are processed,

    Σ_{i,a,b} W_iab ∏_c cosh(λ y_iac) ≤ Σ_{i,a,b} W_iab ∏_c D_ic.

Use the selector of the single outer F with a bank of mR input rows indexed by (i,a), coordinates c equal to y_iac, and cell weights W_iab. Its shared signs τ_c multiply the inner signs s^c_j to give the parent mask s_cj=τ_c s^c_j. The returned outer transforms are exactly those of the parent. Its guarantee and the displayed inequality establish (1).

Suffix products of D and running products of completed coshes, computed separately from the possibly zero weights, give O(mn) additional work per internal node apart from its recursive calls. A per-node direct decoration and mask pass also fits this cost. Include the work of decoding explicit permutations, making the traversal, and reading every child. The recurrence is

    T(A,m) ≤ Σ_c T(B_c,m)+T(F,mR)+O(mn).

It is O(mn log₂ n) for n≥2 by induction since log₂ R+log₂ C=log₂ n. For a formal induction with O(mn) base cost use the majorant K mn (2 log₂ n−1) for n≥2 and large enough K. This also bounds reading the recursive input at m=1. If word operations on O(log(mn))-bit addresses are charged by bit it adds only polynomial logarithmic overhead. Arithmetic uses exact real operations, comparisons, cosh or exp, and square root and logarithm for top-level setup only.

At the root normalize each input by its Euclidean norm, leaving zeros zero. Take all W_it=1 and λ=√(2 log(2mn)). By cosh(v)≤exp(v²/2), the right-hand side of (1) is at most mn exp(λ²/2). An entry larger than λ in magnitude would contribute more than exp(λ²)/2=mn exp(λ²/2). Rescale by the original norm divided by √n to get the requested normalized outputs, which also admits an explicit O(mn) peak check. This is at least as strong as the log(4mn) threshold in H1.

## Why the adversary lies in the class

At one batch the adversary can always choose Walsh with column permutations and switches. Other matrices extending the same transcript need not be in this class. For the base proof every group has direction W, and every switch uses the *same* T=t+W^⊥. In coordinates dual to a basis adapted to W, write column labels as (c,j), with j varying over a W coset, and row labels as (a,b), with a the selected restriction to W. The signs are

    χ_c(b) χ_j(a) ε_c(a),

where ε_c is −1 only if this c is switched and a is the target restriction. Thus the inner matrices are row-signed Walsh and the outer matrix is Walsh. Unusable targets need only Walsh. Frozen completions can always be chosen by continuing the same strategy with empty batches.

At a higher level the outer matrix is Walsh on c, and its c-indexed child has the row permutation σ_c. Within this child write s=(s₁,s₂,s₃) for the permuted row label and e=(u,wu+z,w) for column labels. Choose the binary basis of V_w induced by the u coordinate and p=(0,z,w). If M_w is the binary matrix of multiplication by w, (2) of rounds.md inside the child is exactly

    χ_w(s₃) χ_z(s₂) B_{w,z}(s₁+M_wᵀs₂, j).

For unused pools B_{w,z} is ordinary Walsh in j=u. This is an outer Walsh over w, with inner matrix indexed by w obtained from an outer Walsh over z and the recursive children B_{w,z}. The row relabelling (s₁,s₂) ↦ (s₁+M_wᵀs₂,s₂) is bijective, so an allowed decoration implements it. Physical column reorderings are also allowed. All Walsh factors are themselves built from order two. Explicit row tables can be part of the supplied description, so no field multiplication oracle is needed in the selection algorithm.

Thus the batch lower bound already applies to a class with near-linear compact descriptions and near-linear selection once those descriptions are disclosed. It is an access distinction for the same family. It makes no assertion that the description can be found cheaply from dense entry access.
