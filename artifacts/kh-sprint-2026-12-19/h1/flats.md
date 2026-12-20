# A weighted flat lemma, a dual rank test and growing Walsh neighborhoods

The argument uses the [rank disperser and signed-Walsh alignment](../../../drafts/rank-dispersers-and-hadamard-signing.tex) and [linear-circuit selector](circuit.md). It addresses two promises in [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). All logarithms in the asymptotic parameters can be taken to base two. Let d=2^k.

## Main consequences

1. For a known signed, permuted Walsh center and all sign Hadamards within Kd changes of it, a single deterministically generated list of d poly(k+1) scalar addresses identifies the input up to equality whenever K=O((log(k+2))^{1/8}). This statement charges list generation. Finding the unique input from the replies may require a search.
2. For a Walsh center W and such an input B, the real rank of Δ=(W−B)/2 is at most exp(exp(O(K^8))) for K≥1. The proof gives a different route from the finite-rank theorem in the appendix of [the rank-disperser draft](../../../drafts/rank-dispersers-and-hadamard-signing.tex), avoiding any integer-valued spectral-norm structure theorem.
3. Even with the center, signs and permutations unknown, the raw input can be recovered, signed and transformed deterministically in O(md polylog(4md)) work in the same exact-real model if either K^8=o(log log k), or K^8=O(log k) and the dephased binary rank of B is at most k+c with (c+1)K=O(log k). For a uniform explicit example without a rank promise take K=O((log log k)^{1/9}). These add growing-radius regimes to the previous fixed-K result. No claim about arbitrary Hadamards follows.

## Weighted affine extraction

On a binary cube write ||f||_A for the sum of absolute values of the Walsh coefficients, normalized using uniform expectation. Restriction to any affine flat does not increase this norm, by grouping signed coefficients. Products have norm at most the product of norms by convolution.

**Lemma.** Suppose f is zero-one with ||f||_A≤L, L≥1. Let T be a nonempty subset of its support of relative size ρ=|T|/|supp f|. There is an affine flat F inside the support with

    |F∩T| ≥ |T| 2^{−C (L²+log(1/ρ))}.                                (1)

One may take an absolute C. For the unweighted conclusion T=supp f the loss is only exp(O(L²)).

Here is a proof. Restrict the problem to a flat, initially the whole cube, carrying along f and its surviving target set T. Stop when f is identically one. Use h=f or 1−f, whichever has density β≤1/2, choosing f on ties. This minimizes the norm of the two functions, so the potential ||h||_A never increases under further restrictions, including a new choice of the smaller side. It is positive unless the process has finished.

For any nonzero frequency t with |a_t|≥β/(16L), where a_s are the coefficients of h, call the half-space on which h has higher average the favored half. Restriction to the other half decreases the norm of h by at least 1/(16L). In fact pair the frequencies s,s+t. The identity h²=h gives Σ_s a_s a_{s+t}=a_t. On the unfavored half, pairs with product of the same sign as a_t lose twice the smaller absolute coefficient. That smaller coefficient is at least |a_s a_{s+t}|/β, since |a_s|≤β. Counting each unordered pair once proves the drop.

If h=1−f, there is always such a frequency, since Σ_{s≠0} a_s²=β(1−β)≥β/2 and Σ |a_s|≤L. If h=f, first look for such a frequency also satisfying |a_t|≤15β/16. Given a frequency in either of these cases, restrict to the unfavored half if it retains at least 1/64 of the target. Otherwise take the favored half. In the latter case the relative target size ρ increases by a factor at least (63/64)/(31/32)=63/62, since at most 31/32 of the support of f remains. For the case h=1−f, at most half the support of f remains, so this improvement factor is at least 63/32.

It remains to handle h=f and no frequency of intermediate size. Put H={s: |a_s|>15β/16}. Under uniform sampling from supp f, each character in H has a prescribed sign except with probability less than 1/32. The product of two of them thus has expectation of magnitude greater than 7/8 and has the product sign. The absence of intermediate coefficients implies H is a subspace and the signs multiply. On the corresponding affine coset C of H-perp the density of f is Σ_{s∈H}|a_s|>15β |H|/16. Also Σ_{s∉H} a_s²≤β/16 and hence β |H|≥15/16. Thus f has density greater than (15/16)²>7/8 in C. In particular H is nontrivial.

If C retains less than half the target, a random t in H has its unfavored half retaining more than a quarter of the target in expectation. Every point outside C violates half the equations indexed by H. Choose one such nonzero t retaining at least a quarter and take its unfavored half. This is again a norm drop. Otherwise restrict to C, retaining at least half the target. If not done, h=1−f and stays so through at least the next two favored choices, since the density of 1−f at most doubles in a half restriction. After those two choices the factor in ρ, including the move to C, is at least (63/32)²/2>63/62. If an unfavored choice occurs first, charge the move to that norm drop instead. If the process terminates during these steps there is no further cost.

In summary group steps into blocks as above, each of at most three restrictions. Each block retains at least 1/256 of the current target and hence at least 1/256 of the relative target size. Except possibly the terminal block each either drops potential by 1/(16L), or increases ρ by a factor at least 63/62. At most 16L² blocks can have a norm drop. Since ρ≤1, the total number of blocks is O(L²+log(1/ρ)). Each restriction lowers dimension, and the process cannot remove the entire target. This proves (1). In particular C=70,000 suffices with base-two logs. With x=16L²+1 the number of blocks is at most x+64(8x+log₂(1/ρ)), since log₂(63/62)>1/64. Each costs at most eight bits.

## Walsh signs and explicit identification

Use W[x,y]=(−1)^{x·y}. Orthogonality gives

    Δ Wᵀ=−B Δᵀ,       W Δᵀ W=−d Δ+2 Δ Δᵀ W.

As in the recorded structure proof, every row of Δ Wᵀ and Δᵀ W has absolute sum at most Kd. Consequently ||Δ||_A on both axes is at most K+2K². On any row or column the change indicator has spectral norm at most K, since it differs from that line of Δ by a character. For any two candidate inputs, the indicator of their disagreement is (Δ₁−Δ₂)² and has norm at most 4(K+2K²)². Distinct sign Hadamards differ in at least d cells by applying the first identity between them, or equivalently using Δ=−B Δᵀ W/d. Thus (1) gives a subflat of their disagreement of size at least d 2^{−O(K^8)}, having codimension at most k+O(K^8) in the 2k-bit cube. Generate the universal flat-hitting list from Theorem 1 and Corollary 2 of the [rank-disperser draft](../../../drafts/rank-dispersers-and-hadamard-signing.tex) with codimension parameter min(2k, k+⌈70,000 [4(K+2K²)²]²⌉). This proves consequence 1, including generation time. The known decorations just permute addresses and signs.

## A rank bound for monochromatic flats

Suppose an affine flat F of size n lies in a constant nonzero level of Δ. Then W is constant there. The matrix 1_F has real rank b, and its support splits into b products of disjoint row fibers and disjoint column fibers, of equal area n/b. This follows by writing the flat equations as P x + Q y=c and grouping equal syndromes.

We claim the additional estimate

    b ≤ 4 K²(d/n)^3.                                                   (2)

Write F=a+H and q(x,y)=x·y. For the pairing [(x,y),(u,v)]=x·v+u·y let H^o be the annihilator. Since q is constant on F, q(h)=[a,h] for h∈H and hence H⊆H^o by polarization. The offset matters because q need not vanish on H. Define the orthogonal involution J(X)=W Xᵀ W/d. This is the normalized Fourier transform for that pairing. Write products of functions on cells pointwise in the following definition.

    C_0=W 1_{H^o},       C_1=W 1_{a+H^o},       C=(C_0+C_1)/2.

The transform J fixes W by direct summation and exchanges translation by h with multiplication by (−1)^{[z,h]}. Thus J(C_0) is the average of W(z+h) over h∈H. As W(z+h)=W(z)(−1)^{[z+a,h]}, this average equals C_1. Therefore J(C)=C.

The operator norm of C is at most d/√(nb). In fact the row kernel of H^o is the perpendicular of the column projection of H, and its column kernel is the perpendicular of the row projection. The two projection sizes of H multiply to nb by its fiber description. Thus every nonempty rectangular block of H^o or its translate has area d²/(nb). The corresponding block of C_0 or C_1 has operator norm at most d/√(nb) by Frobenius, and different blocks of each matrix are disjoint on both axes. The same bound holds for their average.

As the pointwise product Δ times W is the change indicator and F⊆a+H^o, we have ⟨Δ,C⟩≥n/2. Apply J(C)=C and the second matrix identity above to obtain

    n/2 ≤ ⟨Δ,C⟩ = ⟨Δ Δᵀ W/d,C⟩
        ≤ ||Δ||_F² ||W||_op ||C||_op/d ≤ Kd·√(d/(nb)).

This proves (2).

## From the weighted lemma to bounded real rank

Apply (1) to the two Boolean functions (Δ²±Δ)/2, each of norm O(K^4). As long as the uncovered support exceeds d/64 cells, one sign has more than d/128 uncovered cells. Take these as T in the lemma, with relative size at least 1/(128K). The resulting monochromatic flat covers at least d exp(−O(K^8)) new cells. By (2) it consists of at most exp(O(K^8)) disjoint rectangular blocks, each entirely in the support. Repetition gives a cover of all but d/64 cells by m≤exp(O(K^8)) products R_i×S_i, each of area at most Kd. The products can overlap. This is only an existence argument.

Here is a way to use them without expanding inclusion-exclusion. The case Δ=0 is trivial, so assume m≥1. Assign each covered change to one containing product. Let Δ_i be Δ on cells so assigned to i and zero elsewhere, and Δ_* the remaining changes. Use a truncated singular value decomposition within each R_i×S_i, keeping the components of Δ_i with singular value strictly above √d/(64m√K). Call the resulting matrix Z_i and put Z=Σ_i Z_i. Since Σ_i ||Δ_i||_F²≤Kd,

    rank Z ≤ 64² m² K² = exp(O(K^8)).

Write E=Δ−Z as a sum of blocks E_i=Δ_i−Z_i and the individual nonzero entries of Δ_* as further singleton blocks. Denote the row and column supports available to each such block by R_i,S_i. Then

    η = Σ_i ||E_i||_op √(|R_i| |S_i|) / d ≤ 1/64+1/64=1/32.

We need the following slight variant of the inverse argument in the draft. Put M=2 Eᵀ B/d. For every j≥1,

    ||B M^j||_max ≤ (2η)^j.

Expand into products B E_{i₁}ᵀ B ... E_{i_j}ᵀ B. At the ends the restricted row and column of B have Euclidean norms √|S_{i₁}| and √|R_{i_j}|. Between consecutive blocks the restricted B has operator norm at most √(|R_{i_h}| |S_{i_{h+1}}|) by Frobenius. Multiplication of these bounds charges each block exactly its displayed factor. This proves the estimate after summation with the prefactor. Since B is invertible, the geometric series for M converges. Now (W−2Z)ᵀ=(I+M) Bᵀ, so d(W−2Z)^{−ᵀ}=B(I+M)^{−1} agrees with B to entrywise error at most 2η/(1−2η). It follows that

    P=(W−d(W−2Z)^{−ᵀ})/2

has rank at most rank Z by the inverse-difference identity and approximates Δ within 1/4 in every entry. Representatives of distinct integer rows of Δ in the row space of P are within the sup ball of radius 5/4 and are mutually separated by at least 1/2. By disjoint balls of radius 1/4 in that space there are at most 6^{rank Z} of them. The same holds for the columns. This proves consequence 2, including a bound on the number of distinct signed row and column patterns. The binary rank of the support is at most the real rank of Δ by reduction of integer minors.

## Pattern bound with a rank promise

There is a shorter argument for the number of different error patterns if the raw input B has dephased binary rank at most k+c and K(c+1)=O(log k). It avoids the real-rank proof and permits the larger radius K^8=O(log k). As usual consider K≥1. Use the true coordinates of any center and undo the decorations, so the binary input is M[x,y]=x·y+E[x,y] of binary rank at most k+c+2, since undoing the dephasing can add at most two to rank. Put u=c+3, for integer c≥0. Delete from E every row and column with more than d/(8u) changes on its full line, losing at most 8Ku lines of each kind.

The remaining block has binary rank less than u for sufficiently large k. Otherwise choose an invertible u-minor E[I,J] in it. The union of the changes of rows I has size at most d/8 and likewise for the columns J. Choose k independent row labels outside the changes of J, avoiding I, each with at most 4K changes on its line. This is possible because more than half the cube remains after excluding the d/8 forbidden rows, u selected rows and at most d/4 rows of width greater than 4K. Next choose k independent column labels outside J avoiding the changes in I and in the k added rows. Again more than half remain since 4Kk+u+d/8<d/2. All entries of M on this augmented minor agree with the Walsh bits except for the original I×J block. Its k×k clean block is invertible and the binary Schur complement is exactly E[I,J], since the Walsh bits have rank k. This contradicts rank M≤k+u−1.

Restoring the deleted rows and columns gives binary rank E at most u−1+16Ku. In particular E has k^{O(1)} distinct patterns on each axis. This bound applies afresh at any center of radius O(Kd), including an imperfectly aligned one.

## Hidden alignment for growing K

This section uses the alignment proof in Section 5, “Recovering a center”, of [the paper](../../../drafts/rank-dispersers-and-hadamard-signing.tex). The following choices replace that proof's two uses of bounded-complexity line covers. Under either hypothesis of consequence 3, assume K≥1 and a known upper bound P_0=(k+2)^a on the number of distinct patterns of error indicators on each axis at any center of radius K'd with K'=K+12⌈100K⌉. In the first regime such a bound with a=1 holds for sufficiently large k by consequence 2, because (K')^8=o(log log k). In the second it follows by the preceding argument with an absolute exponent depending on the promise constant. All estimates are for sufficiently large k with the stated bounds. Use prescribed bounds on K,c and those constants rather than the actual distance or patterns. Finite exceptional dimensions can be handled by a scan and exhaustive search.

This pattern bound remains true on restriction to any chosen lines. Use q=⌈8(a+1) log₂(k+2)⌉, n=2^q, τ=d/n^4, t=6q, and the same disjoint panels and R=2⌈Kn^4⌉+1 attempts as in the draft. The argument using a bucket of n columns with a common observed prefix now uses only P_0²<n possible pairs of ideal labels and separating error patterns. The Walsh independence test and the accounting of reserved rows are unchanged.

Second, for a near-full prefix p≥k−q use the same distinct-label small-bias sample but choose its field size Q to be the smallest power of two at least n^4(k+1), so its bias is at most n^{-4}. The image of the errors on one row under the unknown ideal surjection to p bits is dominated by the nonnegative fiber sum h of the row error indicator. Its expectation is the number of errors divided by 2^p, and ||h||_A≤2^{k−p} K≤nK. Indeed conditional expectation keeps just the coefficients of the quotient, and the fiber sum scales by the fiber size. Thus on any translate of the sample an all-light row spoils at most

    τ/2^p + nK/n^4 ≤ (1+K)/n³

of the labels. For observed images one needs at most P_0 translates in addition to the ideal image. The total for all panel rows including the anchor is at most (p+1)(P_0+1)(1+K)/n³. One additional light row keeps this below 1/12. The previous representative-pair argument therefore works. At p=k the same estimate on a row with at most d/100 errors is 1/100+K/n^4. Use e=⌈100K⌉ in majority decoding and comparison. After completing the signed label permutations, transposed decoding has contamination at most 2e/Q² from wrong addresses in addition to the own-line estimate. Thus the original comparison argument returns a Walsh center at distance K'd for K'=K+12e=O(K). All sizes and operation counts here are polynomial in k times d. No unknown pattern table or affine flat has to be generated to run the procedure.

## Testing the moving prediction

Undo the recovered center's signs and permutations. Work with Δ and E=Δ² at distance at most K'd. By the pattern bound, E has at most P_0 patterns on either axis and also has binary rank r≤P_0. The distinction between the rank and the number of patterns matters in the next two steps.

Use binary Schur-complement pivots of E, retaining all pivot lines as in [the pivot proof](probes.md). At width s≤r with invertible minor E[I,J], predict E by

    F=E[:,J] E[I,J]^{−1} E[I,:].

A differing cell increases the pivot width. Group the row labels x by their observed E[x,J], and the column labels y by E[I,y]. This uses at most P_0 classes on each axis and F is constant on each class product, even if 2^s is too large to enumerate.

First check whether the prediction P=W(−1)^F is Hadamard, pointwise. For each pair of row classes U,V, let σ(y) be the sign multiplier in the product of a predicted row in U and one in V, which is independent of their particular labels. The unnormalized Walsh transform of σ at z is the inner product of any such pair whose labels differ by z. The XOR convolution of 1_U and 1_V counts available pairs. A nonzero z with nonzero transform and positive count gives a pair to find by one scan. Reading its two actual rows supplies a discrepancy. These tests over all class pairs cost d poly(k+1).

Second, test whether F predicts too many changes. For each product R×S of classes where F=1, we will probe poly(k+1) pairs. Agreement on these pairs implies that at least half the product really consists of changes. Thus complete agreement implies |supp F|≤2K'd even though there was no such promise on the moving prediction. This is the step that avoids paying a spectral-norm factor exponential in the pivot width.

Here are details of the probes for one product. For each nonempty known U⊆G and tolerance 0<δ≤1 one can deterministically obtain a multiset of N=O(δ^{−2} log(2d)) points of U whose empirical mean of every character differs from its U-average by less than δ. Compute the true averages μ_t by a Walsh transform. For provisional samples z₁,...,z_i minimize at each new choice the potential

    Σ_{t,ε=±1} exp(εδ Σ_{j≤i} (χ_t(z_j)−μ_t)),

where the outer sum ranges over all t and both signs ε. By the bounded-variable exponential-moment inequality for a variable in [−1,1], the expected next potential under a uniform point of U is at most exp(δ²/2) times the present value. Thus the minimum is at most this. At N>2 ln(2d)/δ² the potential is strictly less than exp(Nδ²), proving the assertion. At each step the potential for a candidate z is a constant plus a linear combination of χ_t(z), since exp(εδ χ_t(z))=cosh δ+ε χ_t(z) sinh δ. The weights for χ_t(z), after dividing by sinh δ, are 2 sinh(δ(D_t−μ_t)), where D_t is the accumulated discrepancy **before** the new draw. The subtraction of μ_t pays for the next draw. Evaluate all candidates by one Walsh transform and scan U. The total cost is O(N d(k+1)) in exact arithmetic with exponential, comparisons and short indices.

Take δ=1/(8(K'+2(K')²)²) and independent lists for R and S in the sense of a Cartesian product. For every character on the two cubes the empirical mean differs from its true R×S-average by at most 2δ, by subtracting products of two means of magnitude at most one. Thus the difference on E is at most 2δ ||E||_A≤1/4 by the bound on Δ. If all probes agree with F, the actual change density is at least 3/4, more than required. Nonempty lists for all class products can be generated and tested in d poly(k+1) time.

Finally, after both tests pass, P is a sign Hadamard within 2K'd of W. Apply consequence 1 with this radius to W and compare the actual input and prediction on that list. A miss proves equality. All tests use only d poly(k+1) total operations across at most r+1 pivot stages. This argument also works at known Walsh coordinates whenever one has a poly(k+1) promise on the number of different error rows and columns and K=O((log k)^{1/8}).

To select and return all transforms, compute one ordinary Walsh transform per row class with that class's column multipliers incorporated in the input. Restrict each result to the corresponding rows. This gives an explicit signed linear circuit for B of size O(d P_0 (k+1)), with all wiring and decorations constructed within budget. Apply [the circuit algorithm](circuit.md) for mask selection and evaluate the circuit on all m signed inputs. This uses the exact-real model of that result, including large integer registers, and gives the requested peak factor √(2 ln(4md)/d). The total work is O(md polylog(4md)). This proves consequence 3.

## Example and limits

For a paired rectangle of area d the horizontal and vertical directions are perpendicular. Its rank b equals one, and H^o=H after translating to the origin. The dual test (2) becomes the familiar fact that such a switch is compatible with the inverse identity. In contrast the graph of an invertible alternating map can have d points and constant Walsh sign, but its incidence matrix has rank d. For K fixed it cannot be a monochromatic subflat of the change when d>4K². The use of both Hadamards in the dual test matters. A sparse binary array with small spectral norm alone could be exactly this graph.

The first result is a short explicit address list for identifying a neighborhood. It leaves a decoding cost. Without a rank promise the raw algorithm currently pays the smaller double-logarithm growth in K to control moving predictions and the number of Walsh transforms in the circuit. Avoiding a separate transform per pattern, or improving the real-rank bound, could narrow this gap.

## Finite checks

Run `python3 -B flats_check.py` next to `entropy_check.py`. The first part checks the restriction and subgroup rules on all 6,305 three-color assignments with a nonempty target on eight points. It also uses one point outside a 64-point flat in a cube of order 256 to exercise the branch where the target avoids the large coset. The dual-transform test enumerates all 768 sign Hadamards at order four against the Walsh center and checks 18,336 monochromatic changed flats with multiplicity, including 5,040 with different dual supports and 7,392 of rank greater than one. This tests the use of the offset in J(C₀)=C₁. The tests do not run the large-radius procedure or verify the asymptotic constants.

Run `python3 -B pivot_class_check.py` in the same directory. It checks the character sampler on two known nonaffine sets with 135 samples and tolerance 1/4, using ordinary floating-point potential comparisons and exact integer counts for the resulting character errors, respectively 0 and 62/2160. The replay compares the Walsh choice to direct potential evaluation at every step with absolute tolerance 1e−10. A regression starts with {0,1,2,4,7} at order eight. Without subtracting the next μ_t the first weights vanish and the first choice 0 loses to 1 by 4(c−1)²(4c²+2c−1)>0 for c=cosh(2δ/5), about 0.000506 at δ=1/4. At order 32 the class-product orthogonality and XOR-count tests agree with direct calculations on 11,264 ordered pairs with multiplicity. This does not test the exact-real comparisons in the full parameter range.

## Combined scope

For example the second version of consequence 3 applies simultaneously at K=⌈(log k)^{1/8}⌉ and excess binary rank c=⌈(log k)^{7/8}⌉ up to absolute constants, with no axes supplied. A promise of K near one alone uses the unconditional rank result. A promise of small binary rank alone still lacks a charged deterministic generator covering all current discrepancies. For that case see [the weighted width estimate](entropy.md) for a probe bound and [the residue calculation](factor-codes.md) for a selector once labels have been learned.
