# Polynomial-radius reconstruction around Walsh

Suppose d=2^k, 1≤K≤d a supplied integer upper bound, W[x,y]=(−1)^{x·y} on G=F₂^k and B a sign Hadamard with at most Kd disagreements with W. This note gives deterministic exact reconstruction in d poly(K,k+1) charged operations, for the exact-real model of [the sampler](flats.md) and [the circuit proof](circuit.md). The main algorithm uses known center coordinates. When the axes and signs are hidden, first use [whole fibers](fibers.md), then here use the new radius parameter min(d,1201K) unless the initial scan already suffices. The fallback uses a dense circuit, allowed there because d=O(K(k+1)³). Outside the fallback the output consists of the list of all differing cells, hence a linear circuit of size O(d(k+1+K)). Composing with the circuit proof gives the requested selector and every transform in md poly(K,log(4md)) work. The exponents are absolute and very large.

Write Δ=(W−B)/2, E=Δ² pointwise, L₀=K+2K² and L=L₀². On a finite binary cube use uniformly normalized Walsh coefficients and write A-norm for their absolute sum. Restriction to affine subspaces and pullback by affine maps do not increase this norm by grouping signed coefficients. Products are submultiplicative. Orthogonality gives

    Δ Wᵀ=−B Δᵀ,       W Δᵀ W=−d Δ+2 Δ Δᵀ W.

Thus each row of Δ Wᵀ or Δᵀ W has absolute sum ≤Kd. Every line of Δ or E has A-norm ≤K since they differ there by a character. Summing absolute values in the second identity using Δ(Δᵀ W) gives joint A-norm ≤L₀ on Δ and hence ≤L on E.

## An arbitrary target has a dense affine rectangle

For every T⊆supp E with n=|T|≥d/64 there are affine R,S⊆G such that

    d/H ≤ A=|R||S| ≤ d,       |T∩(R×S)|/A ≥ 1/H,                    (1)

with an explicit H polynomial in K. Neither the target nor the rectangle needs to be computable.

Write N=d² and e=|supp E|. The additive energy ℰ(T) counts ordered quadruples with zero sum. Parseval, Hölder and interpolation give

    n/N ≤ ||hat 1_T||₄ ||hat E||_{4/3}
        ≤ (ℰ(T)/N³)^{1/4} L^{1/2} (e/N)^{1/4}.

Thus ℰ(T)≥n⁴/(L²e)≥n³/M for M=64 K L². Here frequency norms use counting measure.

For clarity an elementary Balog–Szemerédi–Gowers argument supplies explicit losses. Let α=1/(2M) and P consist of sums having at least αn ordered representations in T². Then |P|≤n/α. The other sums contribute at most αn³ energy, so the bipartite graph on two copies of T with edges x+y∈P has density at least α. Call a pair on the first side bad if it has fewer than α²n/64 common neighbors. For X the neighborhood of a uniformly random vertex on the second side, the mean of |X|² is ≥α²n² and the expected number b(X) of ordered bad pairs in X² is ≤α²n²/64. Some X satisfies |X|²−16b(X)≥3α²n²/4. In particular |X|≥αn/2. Discard vertices incident as first endpoint to more than |X|/4 bad pairs in X, retaining T' of size ≥αn/4. For x,x'∈T' there are ≥|X|/2 choices of z∈X good with both. Each gives at least (α²n/64)² walks x,y,z,y',x' in the graph. The four edge sums determine the walk given x and add to x+x'. Fix one representative pair for each value x+x'. Counting these walks gives

    |T'+T'| ≤ |P|⁴ / ((αn/4)(α²n/64)²) ≤ D |T'|,   D=2^16 α^{−10}.

By [Gowers, Green, Manners and Tao, Theorem 1.2 and Conjecture 1.1](https://arxiv.org/pdf/2311.05762v2#page=2), T' is covered by at most 2D¹² cosets of a subgroup of size ≤|T'|. Some affine F of size ≤Kd contains ≥d/U points of T, with U=512 D¹²/α.

On F the mean of the pointwise product Δ⊙W equals the change density, at least 1/(KU). Therefore some Fourier coefficient of W restricted to F has magnitude at least 1/(KUL₀). The phase is a quadratic q on the direction of F after parametrization. If r is the rank of its polar bilinear form, each such coefficient has squared magnitude ≤2^{−r}. Indeed squaring and averaging over differences h gives zero from directions outside the radical by the nonconstant linear phase in the base point. On each coset of the radical q is affine. Splitting each coset into constant-sign pieces gives at most 2(KUL₀)² flats. Choose one F'=a+V with W constant and at least d/J points of T, where J=2U(KUL₀)². Write n'=|F'|. For the nondegenerate pairing [(x,y),(u,v)]=x·v+u·y we have V⊆V^o by polarization, and hence n'≤d.

Here is the version of the dual estimate from flats.md needed for a partially changed flat. The indicator of F' splits into b rectangles, each of area n'/b, disjoint on both axes. This follows directly by writing the flat equations P₁x+P₂y=c and grouping equal syndromes. The sizes of the two projections multiply to n'b. Let ℐ(X)=W Xᵀ W/d, the orthogonal involution given by the normalized Fourier transform for the displayed pairing, and

    C₀=W 1_{V^o},     C₁=W 1_{a+V^o},     C=(C₀+C₁)/2

with pointwise multiplication. The transform ℐ fixes W. Thus ℐ(C₀)(z) is the average of W(z+h) over h∈V. Since h₁·h₂=[a,h] on V, this average equals C₁(z). Hence ℐ(C)=C. The two fiber sizes of V^o are d divided by the corresponding opposite projection sizes of V. The blocks of C₀ and C₁ therefore have area d²/(n'b), and disjoint axes within each matrix. Frobenius on each block gives ||C||_op ≤ d/√(n'b).

Everywhere Δ⊙W≥0 and F'⊆a+V^o. Using the unnormalized Frobenius pairing, the second identity and ℐ(C)=C gives

    d/(2J) ≤ ⟨Δ,C⟩ = ⟨Δ Δᵀ W/d,C⟩
             ≤ ||Δ||_F² ||W||_op ||C||_op/d ≤ Kd √(d/(n'b)).

Consequently b≤4K²J³. One block contains ≥d/(4K²J⁴) points of T, proving (1) with H=4K²J⁴. In particular this use of positivity allows zeros of Δ on the constant-W flat.

## An upper tail bound for small-bias translates

A δ-biased multiset in a binary vector space makes every nontrivial character have mean of magnitude ≤δ. Its empirical average of any function differs from the uniform average by at most δ times its A-norm. A surjective affine image retains this property in the target affine space. On b bits such multisets have polynomial construction time in b+1 and δ⁻¹. For example take the first b powers u^j starting at j=0, use output bits ℓ(vu^j) for u,v varying over F_Q and ℓ a fixed nonzero linear functional, and Q the least power of two at least max(2,b/δ). A nontrivial character averages to zero in v except on at most b−1 roots in u. Trial division to find an irreducible polynomial costs poly(Q).

Let g be zero-one with A-norm ≤L on a binary vector space, let V be a subspace of size s, and put

    f(t)=Σ_{v∈V} g(t+v),        μ=E_uniform f.

For δ-biased t and P≥1,

    Pr[f≥P] ≤ 4μ/P + 16(1+log₂ s)δ L².                                 (2)

The same holds on affine ambient spaces after translation. For z∈V* write h_z(t) for the normalized z-coefficient of v↦g(t+v). Grouping ambient coefficients gives ||h_z||_A≤Λ_z, where Λ_z is the absolute mass of the ambient coefficients restricting to z. Thus ΣΛ_z≤L. Moreover

    Σ_z h_z(t)²=f(t)/s,         |h_z(t)|≤ f(t)/s.

On the event Q≤f<2Q, the groups with Λ_z>8LQ/s number ≤s/(8Q), so contribute at most Q/(2s) to the square sum. Hence

    g_Q=s Σ_{Λ_z≤8LQ/s} h_z²

is ≥Q/2 on that event, is everywhere between 0 and f, and has A-norm ≤8L²Q by summing sΛ_z². Therefore the probability of this event is at most 2μ/Q+16δL². Sum over Q=P,2P,4P,... up to s to prove (2). The cap |h_z|≤f/s is important when a single translate could be almost completely filled.

## Finding neighborhoods that cover changes

Take

    δ=1/(2^12(2k+1)H⁴L²),       P=2^10 K H⁵,       D₁=2^20 K² H⁹.

For each 0≤r,s≤k with 2^{r+s}≤Hd, use the lossless rank disperser of [the rank-disperser draft, Theorem 1](../../../drafts/rank-dispersers-and-hadamard-signing.tex), at dimensions (k,r),(k,s). Take V₁,V₂ the images of the respective transposed binary maps, skipping deficient ranks and using the zero space at rank zero. For every such pair and every t in one δ-biased multiset in 2k bits, probe all entries of

    t + (V₁×V₂).

If there are more than P changes in this grid, ignore the grid. Otherwise read the entire row u and column v at each changed hit (u,v). For each such hit record the rectangle

    {x:E(x,v)=1} × {y:E(u,y)=1}

when its area is at most D₁d. The list has q=poly(k+1,K) rectangles, accounting for repetitions. The grids, line reads and construction cost at most d poly(k+1,K). No step enumerates the unknown affine flats in (1).

Suppose T consists of changes outside all recorded rectangles and |T|≥d/64. Use R×S from (1), and choose r,s its respective codimensions in G. Then 2^{r+s}=d²/A≤Hd. By the rank disperser one generated V₁ complements the direction of R, since the matrix of its defining independent equations restricts invertibly to V₁. Likewise choose V₂ for S. Each shifted grid for this pair meets R×S in a single point (u,v), a surjective affine function of t. These points are δ-biased in R×S.

Consider the function on R×S

    Γ(u,v)=E(u,v) A⁻¹ Σ_{(x,y)∈T∩(R×S)} E(u,y)E(x,v).

Its values lie in [0,1], and its A-norm is at most LK². Its uniform mean is ≥H^{−4}. Indeed replacing E on R×S by the target indicator only decreases the expression. With that replacement the mean is the probability that a uniformly sampled ordered quadruple (u,x,v,y) in R²×S² gives four target incidences. This is at least the fourth power of the target density by applying Cauchy–Schwarz first to the common-neighbor densities and then to individual degrees. The empirical mean is therefore at least H^{−4}−δLK².

The uniform mean grid count is at most KH since the grid has size ≤Hd. Apply (2) to g=E and threshold P. Also apply (2) to E on R×G with V={0}×G, and to E on G×S with V=G×{0}. The two counts are the full row and column widths at u,v. Their uniform means are at most Kd/|R| and Kd/|S|. Use respective thresholds

    2^10 H⁴ Kd/|R|,         2^10 H⁴ Kd/|S|.

In the width tests the ambient point may be obtained by adjoining an independent uniform coordinate to u or v, since the count ignores that added coordinate and the resulting distribution is δ-biased. Each of the three failure probabilities is ≤1/(128H⁴). On the remaining points the width product is ≤2^20 H⁸ K² d²/A≤D₁d. Since Γ≤1, some remaining point has Γ>0. It is a changed hit and its recorded rectangle contains a target point, a contradiction.

Thus the recorded rectangles cover all but fewer than d/64 changes.

## A computable low-rank approximation

Denote the recorded rectangles by R_i×S_i. If q=0 then no cells change by the minimum distance d, which follows from Δ=−BΔᵀW/d. Otherwise, assign each covered row x to a rectangle containing it with largest |S_i|, breaking ties by order. Replace R_i by its assigned subset R'_i and replace S_i by S'_i=⋃_{j:|S_j|≤|S_i|} S_j. The new products have disjoint row sets and cover the original union. Each has area at most qD₁d. Read the new products in full, at total area at most Fd for F=q²D₁. Drop empty products.

Use tolerance

    ε=(64 F K L₀)^{−4}.

For each nonempty R'_i take a multiset of O(ε^{−2}(k+1)) of its points with means of all characters within ε of their true means on R'_i. The deterministic character sampler of flats.md, section “Testing the moving prediction”, takes O(d poly(k+1,ε⁻¹)) exact-real work per product. For clarity its potential after j samples is Σ_{t,σ=±1} exp(σεD_t), where D_t is the sum of the j deviations from the true mean μ_t of character t. The means cost one Walsh transform. At each step choose the point minimizing the next potential. The average next potential under a uniform point of R'_i is at most exp(ε²/2) times the previous one, by the bounded exponential moment inequality. Thus more than 2 ln(2d)/ε² points suffice. The part of the next potential depending on the candidate z equals

    2 sinh(ε) Σ_t sinh(ε(D_t−μ_t)) χ_t(z),

computed for all z by one Walsh transform. This allows arbitrary input subsets R'_i.

Fix a block A=Δ[R'_i,S'_i] of area a. Locally let the Gram matrix G=AᵀA/|R'_i| and G' the sample average of the row outer products. Each entry satisfies |G−G'|≤ε K² by the spectral norm bound on products of two columns of Δ. Let P_i be orthogonal projection onto the span of the sampled rows. The matrix G' kills its orthogonal complement. With U=A(I−P_i),

    ||U||_op² ≤ |R'_i| ||G−G'||_op ≤ a ε K².

Moreover ||U||_F²=⟨U,A⟩≤L₀√a ||U||_op, since A is a linear combination of restricted character products with coefficient absolute sum at most L₀, and each product is an outer product of two vectors whose Euclidean norms multiply to √a. It follows that

    ||U||_F² ≤ L₀ K √ε a,          Σ |U_{xy}| ≤ √(L₀ K) ε^{1/4} a.

Let Z equal A P_i on each such block and zero elsewhere. The disjointness of the row sets and the bound on uncovered changes give

    ||Z||_F² ≤ Kd,     Σ |(Δ−Z)_{xy}| ≤ d/32,     ||Δ−Z||_F² ≤ d/32.

One never needs to build the large Gram matrix G. For a maximal independent set of sampled rows collected as a matrix C, the factors of A P_i can be taken as A Cᵀ(CCᵀ)^{−1} and C, with the zero case using no columns. Extend each factor by zeros, and concatenate to produce Z=X Yᵀ with rank bound r=poly(K,k+1). This uses polynomial work in the sample count per cell or axis entry, hence d poly(K,k+1) work overall.

## Recovering every cell without enumerating all row patterns

Set M=2(Δ−Z)ᵀ B/d. Its maximum absolute column sum is at most 1/16 by the entrywise sum bound. Its operator norm is at most 2/√32<1/2 by the Frobenius error. Since (W−2Z)ᵀ=(I+M)Bᵀ, the matrix

    B' = d (W−2Z)^{−ᵀ} = B(I+M)^{−1}

exists. Its maximum entrywise difference from B is at most 1/15 by the series expansion and the column-sum bound. Also ||B'||_op≤2√d. Write

    P=(W−B')/2=−W Zᵀ B'/d.

Then ||P−Δ||_max≤1/30 and ||P||_F²≤4Kd. The inverse update identity gives the explicit rank-r factorization

    P=−(W Y/d) (I_r−2 XᵀW Y/d)^{−1} Xᵀ W.

The small inverse exists by invertibility of (W−2Z)ᵀ and the determinant lemma. All factors are obtained using r Walsh transforms per side and ordinary matrix arithmetic on r columns in d poly(K,k+1) work. The case r=0 gives the zero predictor.

For any factorization P=A₁ A₂ᵀ, prepare the r by r Gram sums Σ_{x∈I} A₁[x,:]ᵀ A₁[x,:] at every dyadic row interval I, and similarly for A₂ and the column intervals J. Each list costs O(dr²) by a binary tree. The sum of P[x,y]² over I×J is the trace of the product of its two Gram sums. Recursively split the whole product, for example first on the row bits and then the column bits, pruning whenever this sum is below 1/4. No changed cell is lost. The surviving leaves are exactly the changed cells by the uniform error estimate. At each depth the retained products are disjoint and number at most 16Kd by the total squared norm. Thus the work is d poly(K,k+1), including all visits to children of surviving nodes.

The output has at most Kd cells. The sign table is Walsh plus their explicit corrections. The reconstruction proves only a polynomial rank bound for an entrywise approximation, without a polynomial bound on the exact real rank. All the storage and time bounds above pertain to the stated exact-real model. In particular the potential comparisons are exact, and the rank-disperser construction and the use of the earlier circuit selector retain their respective assumptions.
