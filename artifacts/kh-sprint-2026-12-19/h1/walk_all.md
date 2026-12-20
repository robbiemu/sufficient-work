# A charged deterministic sign algorithm for arbitrary dense sign matrices

This [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) construction uses rectangular products for dense arrays. The [scan proof](scan.md) reuses Section 2 and changes the direction step. Its arithmetic bound requires long encoded integers, and it only returns a mask.

## Result and model

Given m,d≥1, a bank of m real rows x_i of width d and a supplied d×d sign matrix A, put H=A/√d. For every fixed 0<t<1/2 let

  n=min(m,d),  M=2md,  L=ceil(log(64M)),  λ=√(2 log(4md)),
  χ(t)=max{3−t, 1−t+ω(1,t,1), ω(1,1+t,1)}.

Here ω(a,b,c) is the arithmetic exponent of multiplying dimensions N^a×N^b by N^b×N^c. All logs are natural except log₂. The exponent statements apply to fixed t computable at the stated cost, including the choices below. There is a deterministic algorithm selecting one mask s∈{−1,+1}^d and returning all H diag(s)x_i, such that simultaneously

  ‖H diag(s)x_i‖∞ ≤ ‖x_i‖₂ λ/√d.

For each ε>0 the work, including setup, access, selection, transform and explicit peak checking, is

  O_{t,ε}(d² + md + md² n^{χ(t)−3+ε} polylog(4md)).

The model uses exact real arithmetic, comparisons, exponentials, square roots, logarithm setup and ordinary indexing. Ceilings of positive setup parameters can be obtained by doubling and binary search. Input access is charged, including a scan of all d² signs. For a supplied normalized Hadamard recover A by taking the signs of its entries. The normalized-Hadamard promise need not be tested, because no orthogonality is used. This is an arithmetic bound, with no claim on finite precision, practical running time or a new record for rectangular multiplication.

With the rectangular bound in Uznański, [arXiv:2610.10494v2, Corollary 1.2](https://arxiv.org/pdf/2610.10494v2), one has ω(1,k,1)≤2 for k≤1/2 and ≤1+k+1/(4k) otherwise, over characteristic zero. For fixed ε the exponent convention permits fixed finite bilinear identities applied recursively. See also Lemma 6.1 of that paper. Their constants are independent of the input. Taking t=(√7−1)/4 balances 3−t and 2+t+1/(4(1+t)), so the work is

  O_ε(d² + md + md² n^{−(√7−1)/4+ε} polylog(4md)).

In particular, m=d gives exponent (13−√7)/4+ε, about 2.58856+ε, after absorbing logarithms by decreasing the internal ε. Alternatively, the older bounds of Vassilevska Williams, Xu, Xu and Zhou, [arXiv:2307.07970, Table 1](https://arxiv.org/pdf/2307.07970), give ω(1,0.3,1)=2 and ω(1,1,1)≤2.371552. Taking t=0.3 and splitting the long product into square products gives χ(t)≤2.7. Thus the polynomial saving does not hinge on the newer exponent. Neither version reaches the near-linear H1 target. For bounded m this algorithm does not improve the quadratic order of the supplied-matrix scan.

The starting points are the exponential estimator of [Sao et al., Theorem 7.1 and Open Problem 2](https://arxiv.org/html/2609.05641v1#S7) and the gradual walk viewpoint of [Ghaffari, Grunau and Rozhoň](https://arxiv.org/abs/2311.13764). A direct run on an expanded matrix of 2md constraints in d variables would expose Θ(md²) entries. The proof below accounts for a compressed implementation. We use increasing input-index order unless indicated otherwise. Minimize with the smallest available group index on ties and choose +1 whenever two signs tie.

## 1. A partition of the input coordinates

Normalize nonzero rows to u_i=x_i/‖x_i‖₂ and use u_i=0 on a zero row. Define

  R=ceil(n^t),    G=ceil(d/R),    η=1/(10⁴ L⁴),    β=η/(100L),    D=√2+1/β.

For this partition only, call an entry light when |u_ij|≤β. Write l_ij=|u_ij| on light entries and 0 elsewhere.

If G<4√d/β, run coordinate conditional expectations directly. To see the cost is inside the claimed bound, G≥d/R≥d^{1−t}/2 implies d^{1/2−t}<8/β, so n^t is at most a fixed power of L. Since χ(t)≥3−t the budget covers O(md²). For completeness, a direct algorithm starts with the sum over i,p,σ=±1 of the expectations of exp(λσ Σ_j A_pj u_ij s_j), where p ranges over d output coordinates. Its initial value is ≤M exp(λ²/2) by cosh(v)≤exp(v²/2). Each coordinate replaces the corresponding cosh factor by the exponential for a chosen sign. Choose the smaller conditional sum, in O(md) work per coordinate. The final sum is <exp(λ²), which proves the required peak. Compute the transforms and check the bounds directly. In the rest of the proof assume G≥4√d/β.

Partition coordinates into G groups of at most 4R positions each, such that each bank row has total light load ≤η in each group. At most G/4 groups can be full at any point, so a uniformly chosen available group has probability at most 2/G at any specified group. At each step assign the next coordinate minimizing

  Σ_{i,g} exp(load_{ig}/β) Π_{j unassigned} [1+(2/G)(exp(l_ij/β)−1)],

where load is the light load already assigned to that group. The preceding probability bound gives nonincrease in expectation, hence under minimization. Initially this sum is at most mG exp(4√d/(Gβ))≤e mG by exp(x)−1≤2x on [0,1] and Σ_j l_ij≤√d. At the end every load is ≤β log(e mG)≤η. Precompute suffix products. For a fixed coordinate only the change from the newly loaded group depends on its destination, so all candidate groups together require O(mG) arithmetic. The partition costs O(mdG+md).

## 2. Rough signing from subset sums

**Lemma.** Suppose c is an M×N real matrix with N≤8d, each row of ℓ₁ norm at most 2 and squared ℓ₂ norm at most 8η. Given the operation of summing any specified subset of columns into an M-vector, we can choose signs τ with |(cτ)_r|≤1/(2L) for every row. This uses poly(L) subset sums and (M+N)poly(L) additional work.

For N=0 there is nothing to do. Otherwise choose the least prime q at least P=ceil(10⁴ L⁴ ceil(log₂(8d+1))). Bertrand's postulate gives q≤2P. Enumerate and trial-divide in poly(L) work. Encode each column index j by the polynomial with its binary digits as coefficients in the field of integers modulo q. Use the q evaluations, one at each field element, as q hash maps to q bins. Two distinct indices collide in at most an η fraction of these maps, by the root bound on their nonzero difference. All bin assignments can be tabulated in N poly(L) work. For L≥5, q≤10⁵ L⁵ and log q<11L.

Start y=0 on the grid of spacing 1/q in [−1,1]^N. Run T₀=12 L q² steps, cycling over the q maps in order. Coordinates at ±1 are frozen. At one step take an independent sign per bin and move every live coordinate in the bin by the common ±1/q. This describes the conditional average used by our deterministic choices. Before assigning the signs, let z_{rh} be the sum of the live c entries of row r in bin h and let

  v_r=q^{−2}Σ_h z_{rh}²,      V_r=the running sum of v_r over steps.

The q vectors z come from subset sums. With θ=4L² the potential after a step is

  Σ_{r,σ=±1} exp(σθ (cy)_r−θ² V_r/2) + (1−1/q²)^{−step} Σ_j(1−y_j²).

Its conditional expectation is at most the previous potential. For the exponential terms use the cosh bound, and for a live coordinate the expectation of 1−y_j² drops by 1/q², at least its current value times 1/q². Frozen terms stay zero. Choose the signs of the bins in increasing order by the smaller conditional expectation, using the remaining cosh factors and the separable survival terms. Maintain cy via the signed z vectors. All operations besides subset sums cost (M+N)poly(L).

Despite adaptively changing live coordinates, at the end

  V_r ≤ (T₀/q²)(Σ_j c_rj² + η(Σ_j|c_rj|)²) ≤ 144 L η.

Indeed, the diagonal in the expansion of the binned squares is counted at most T₀ times, and each off-diagonal pair at most ηT₀ times because a complete cycle is repeated. Use absolute values for those cross terms. The initial potential 2M+N is at most exp(L). A remaining live coordinate would contribute ≥exp(12L)/q>exp(L), since on the grid 1−y_j²≥1/q away from the endpoints. Hence y is a sign vector. The exponential terms imply

  |(cy)_r| ≤ L/θ+θ V_r/2 ≤ (1/4+288/10⁴)/L < 1/(2L).

## 3. A direction with small weighted second moment and bounded coordinates

Suppose a has rows r=(i,p,σ) with σ=±1 and representation

  a_{rj}=U_{iσj}+V_{iσj} A_pj,    |a_{rj}|≤|u_ij|.

For nonnegative weights w of sum one and 0<γ<1 with log(1/γ)≤16L, we construct a direction ξ∈{−1,1}^d such that

  Σ_r w_r (aξ)_r² ≤ Σ_r w_r Σ_j a_rj² + γ,
  |(aξ)_r| ≤ 32DL for every r.

Use two versions of a. The full one is a as given. Its light part a⁰ zeroes the entries with |u_ij|>β and retains the same representation with the corresponding U,V set to zero. The light part is used only to control unweighted individual energies. The weighted second moment always uses the full coefficients.

Inside each group of Section 1 build a balanced binary tree of singleton positions, padding with zero leaves to the least power of two at least 4R. It is at most 8R. Empty groups may be dropped. Start all signs at +1. At a level, for the current blocks B define

  y_{rB}=Σ_{j∈B} a_rj ξ_j,    E_r=Σ_B y_{rB}²,

and analogously y⁰,E⁰ using a⁰. Initially E⁰_r≤1 and E_r=Σ_j a_rj². We maintain E⁰_r≤2 and nonincrease of Σ_r w_r E_r. No per-row nonincrease for the full energies is needed.

For each pair of siblings B₁,B₂ define the column c⁰_{r,pair}=2 y⁰_{rB₁} y⁰_{rB₂}, and c for the full terms. Skip pairs with a wholly padded child, since both products then vanish. There are at most d nontrivial pairs per level. For each row, Σ_pair |c⁰|≤E⁰_r≤2. Both child light sums have absolute value ≤η by the partition, hence max |c⁰|≤2η²≤4η and Σ_pair (c⁰)²≤8η. Apply Section 2 to c⁰ to choose τ. Next choose between τ and −τ using the smaller full weighted change Σ_r w_r(cτ)_r, thus obtaining a nonpositive change while preserving |(c⁰τ)_r|≤1/(2L). Multiply the signs in each right child by the chosen relative sign for its pair. Pairs with a wholly padded child may use +1. The energy changes are exactly cτ and c⁰τ. At most 2L tree levels are needed because R≤d and L≥log(128d). This proves the two invariants by induction.

At the root of every group the vector of full group sums has norm at most D in each constraint. Indeed the light sums have norm ≤√2, while the other group sums have ℓ₂ norm bounded by their ℓ₁ bound Σ_{|u_ij|>β}|u_ij|≤1/β. Thus E_r≤D² at the end even for the full rows. Their weighted energy remains ≤Σ_r w_r Σ_j a_rj²≤1.

Implementation of the subset sums avoids forming a and c explicitly. Expand each selected sibling product into all left-right pairs (j,k), then expand the two factors U+VA. Each resulting term is a coefficient depending on i,σ times one of 1, A_pj, A_pk or A_pj A_pk. Include the child signs and factor 2 in the first coefficient. There are O(dR) terms because the sibling blocks at a level are disjoint and each group has at most 4R original coordinates. A 2m×O(dR) by O(dR)×d product gives the desired M-vector. Writing the arrays costs O((m+d)dR). The same procedure applies to a⁰ or a. The full weighted orientation uses two subset sums to form cτ, the difference over the positive and negative selections. Storing and updating child signs uses d poly(L) work. All zero padding in groups totals O(GR)=O(d).

Compute the final G full group sums explicitly with G products of dimensions 2m×O(R) by O(R)×d, with the U component added by direct sums. Choose final group signs b_g by coordinate conditional expectation for

  Σ_r w_r (Σ_g b_g y_{rg})²
  + γ/(2M) Σ_{r,σ'=±1} exp(σ' Σ_g b_g y_{rg}/D−1/2).

The initial expectation is ≤Σ_r w_r Σ_j a_rj²+γ, by the weighted invariant and the cosh bound with E_r≤D². The final quadratic term is therefore within γ of the required upper bound. Each exponential term also gives

  |Σ_g b_g y_{rg}| ≤ D(1/2+log(2M(1+γ)/γ)) ≤ 32DL.

Compute the conditional expectations from the signed prefix, remaining sum of squares and remaining cosh product in O(MG) work. Apply the resulting b_g to all current signs in group g. This yields the stated direction, and both conclusions also hold if it is globally negated.

## 4. Outer signing with the exact peak constant

The large-coordinate estimate used here is independent of the light-load cutoff β. It allows a polynomial in L for the outer grid.

For each bank entry define t_ij=tanh(λu_ij) when |u_ij|<2/λ and t_ij=0 otherwise. For any final sign s_j and σ=±1,

  exp(λσ A_pj u_ij s_j) ≤ exp(λ² u_ij²/2)(1+σ A_pj t_ij s_j).

For retained entries this follows by factoring out cosh(λu_ij). For discarded entries it follows from λ|u_ij|≤λ²u_ij²/2. Thus ignoring these entries only in the estimator preserves their full contribution in the eventual peak guarantee.

Let

  C=λ exp(4),   B=64 C D L,   γ=1/(10⁶ L² C²),
  K=ceil(10⁶ L B³),  h=1/K,  T=128 L K².

In particular, K,T are polynomial in L. For L≥5, λ≤√(2L), D≤2·10⁶L⁵, so log(1/γ)≤16L and log K≤32L. Start s=0 on the grid of spacing h and freeze coordinates once they reach ±1. Track positive W_r initially 1/M satisfying

  W_r ≥ (1/M) Π_j (1+σ A_pj t_ij s_j).

At each step put c_rj=σ A_pj t_ij/(1+σ A_pj t_ij s_j) for a live coordinate and zero for a frozen coordinate. For retained entries the denominator is ≥1−tanh 2≥exp(−4), and |t_ij|≤λ |u_ij|. For ignored entries the derivative is zero. Consequently |c_rj|≤C|u_ij|. The normalized a=c/C has the affine-in-A representation of Section 3 by evaluating the expression at the two possible signs and taking their half-sum and half-difference. These arrays cost O(md) to form. Apply Section 3 with w_r=W_r/(Σ W) and the specified γ, obtaining ξ. Put

  Z_r=Σ_j c_rj ξ_j,    v_r=Σ_j c_rj².

Then |Z_r|≤B, v_r≤C²≤B², and Σ_r w_r (Z_r²−v_r)≤C² γ. Computing Z and v requires a constant number of 2m×d by d×d products and scalar sums, since both c and c² are affine in A_pj.

For orientation b=±1 move each live coordinate by b h ξ_j. The product in the W invariant changes by a ratio

  Π_j(1+b h c_rj ξ_j) ≤ F_r(b)=1+b h Z_r+h²(Z_r²−v_r)/2+10h³ B³.

Indeed, write g(x)=Π_j(1+x c_rj ξ_j) and f=log g. On |x|≤h, hB≤.1 and direct differentiation yields

  |f'|≤|Z_r|+h v_r/(1−hB)≤2B,    |f''|≤2B²,    |f'''|≤4B³.

Hence g≤exp(.2), |g'''|≤exp(.2)(8+12+4)B³, and Taylor's theorem at zero proves the inequality. In particular F_r(b)>0. Update W_r←W_r F_r(b) for the selected orientation. This retains the invariant without computing the original products again.

Choose b minimizing the resulting combined potential

  Σ_r W_r + (1−h²)^{−step} (1/(10d)) Σ_j(1−s_j²).

Averaging both orientations does not increase the survival term. The sum of W increases by at most a factor

  1+h² C² γ/2+10h³ B³ ≤ 1+11·10^{−6} h²/L

on average. Therefore this factor bounds growth of the combined potential under minimization. At the end the potential is ≤1.1 exp(128·11·10^{−6})<1.5. A live coordinate would contribute at least exp(128L)/(10dK)>1.5, a contradiction. Thus the grid gives a full sign mask.

For z_ip=Σ_j A_pj u_ij s_j the per-entry estimate above and the invariant give

  exp(λσ z_ip) ≤ exp(λ²/2) M W_r < exp(λ²/2)·4md = exp(λ²).

This proves the simultaneous peak, including zero rows directly. Compute the transforms from the original, untruncated rows by a final m×d by d×d product followed by scaling. Use O(md) more comparisons and arithmetic to check the peak bounds.

## 5. Work with unequal bank size and width

There are poly(L) choices of direction and poly(L) subset sums per direction. For the long products tile the 2m and d sides by n and the inner dimension O(dR) by nR. The product count is O((m/n)(d/n)²). Each tile costs O_ε(n^{ω(1,1+t,1)+ε}). Forming all coefficients and copying the entries is covered by this bound, since ω(1,1+t,1)≥2+t. For the G short products, each takes O((m/n)(d/n)) tiles of dimensions n×O(R) by O(R)×n. Since G=O(d/n^t), the short product cost is

  O_ε(md² n^{1−t+ω(1,t,1)−3+ε}).

The partition and scalar operations cost O(mdG poly(L)) plus the initial d²+md scan. The 2m×d by d×d products for Z,v and the original signed transforms fit the same long-product allowance by padding. Combining these estimates yields the stated work. For fixed n the calculations and the fallback are also within that formula.

This result uses a full supplied-matrix scan and a large polynomial in logarithms. It gives an asymptotic saving for polynomially growing banks, not a measurement of useful crossover sizes. It is about the peak of the signed transform and supplies no claim of low-bit layer-output reliability.
