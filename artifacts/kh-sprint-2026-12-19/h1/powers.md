# Floor-free evaluation of sums of products by Fourier convolution

This is the integer subroutine for the [scan construction](scan.md#1-common-subset-queries). It uses the elementary discrete Fourier convolution identity and [Kronecker substitution](https://www-verimag.imag.fr/~grenetb/publis/GGPR24.pdf) on bounded integer coefficients. All Fourier approximation, encoding and recovery work is charged. It requires no real constants except 0 and 1. Large integers are exact real register values, never addresses. There is no floor instruction, direct digit access or complex elementary function.

## Interface

Let i range over 2m labels (e.g. row and orientation) and p over d labels. Let X^0,X^1 be integer 2m by d arrays with absolute entries at most an integer J≥1, and let P^0,P^1 be integer d by d arrays bounded in absolute value by 1. Define

  u_{ipj}=X^0_{ij}P^0_{pj}+X^1_{ij}P^1_{pj}.

For 1≤n≤2d, k≥1, supply n lists of k signed subsets, with coefficients e_{sfj}∈{−1,0,1}, 1≤s≤n and 1≤f≤k. There is no dependence of e on i or p. Let W be the total number of listed nonzeros. We compute the exact integers

  z_{ip} = Σ_{s=1}^n Π_{f=1}^k y^{sf}_{ip},
  y^{sf}_{ip} = Σ_j e_{sfj} u_{ipj}.

An empty sum can return zeros directly. For a fixed polylogarithmic degree bound k≤polylog(4md), J≤(4md)^{O(1)}, and W≤d polylog(4md), the count is O((d²+md) polylog(4md)) exact real and short-index operations. Any fixed power of log is allowed in these input conditions. The largest integer register value takes O(md k⁴ log²(4md)) bits. This is an arithmetic bound, with no corresponding bit-time assertion.

Thus sums of kth powers of signed block sums or signed differences work by repeating a list k times. Cross products of two different block sums use k=2. A selected subset of sibling pairs in a balanced merge tree has W≤kd. After applying the lemma to an integer numerator, a common positive denominator can be restored by division by its kth power. A polynomial in these sums can use one call for each monomial, followed by exact scalar weighting. In particular any polylog number of such queries still has the displayed operation bound. The method does not require a Hadamard promise.

## Sizes and exact Fourier identity

Pad the i and p axes to powers of two a≥2m and b≥d, respectively, taking the least such powers. Pad all X,P by zero rows. Put M=ab, r=log₂ M, and choose the integers

  U=8(d+1)(J+1) M²,
  T=16 M² n (k+1) (M U)^k,       V=64 M³ T.

All can be built by additions and multiplications. The group is the product of the cyclic groups of orders a and b. Use the two-dimensional unnormalized forward DFT F with negative phases and the unnormalized backward DFT G with positive phases. Then G F=M times the identity. Write * for group convolution. In exact arithmetic

  F(y^{sf})_{αβ} =
      Σ_{j,l=0,1 on l} e_{sfj} F_a(X^l_{:j})_α F_b(P^l_{:j})_β,
  C=Σ_s F(y^{s1}) * ... * F(y^{sk}),          G C = M^k z.

The first sum ranges over all j and both l. The last identity follows by expanding the convolution and summing the backward characters, or by G(f*g)=(Gf)(Gg) pointwise. The two Fourier axes remain separate only when constructing the column codes. They are convolved together later. This is what permits a diagonal product of the original entries.

## Integer generation of twiddles

For every power of two t up to max(a,b), generate every needed unit phase as a rational complex pair with common denominator V and Euclidean error at most 1/T. Use 1,−1 and i for the positive primitive roots at t=1,2,4, respectively. To pass from t to 2t for t≥4, start from the approximate primitive cosine c and sine s and compute

  c' = round_V(√((1+c)/2)),     s' = round_V(s/(2c')).

Here and for phase generation only, round_V approximates to within 1/V by a multiple of 1/V. Nonnegative cosine and sine are kept in [0,1]. The square-root step is a binary search on the integer numerator in [0,V], comparing squares, and the other step uses cross multiplication. Each costs O(log V) exact comparisons and arithmetic. The search can construct the integer from most to least significant powers of two by the comparisons, so rounding never uses a machine floor. The formulas follow from the half-angle identities for the positive primitive root.

The exact and computed c' are ≥1/2 since c≥0 and V≥8. If the prior cosine error is e_c, the new one is at most e_c+1/V by the difference of the two squares before rounding. A prior sine error e_s becomes at most e_s+2e'_c+1/V by the displayed division and the bound on c'. Over at most r stages the cosine error is ≤r/V and the sine error is ≤(r²+2r)/V. So the primitive complex error is ≤4M²/V. Generate successive powers by multiplication by that approximate primitive and rounding both parts to the same denominator V, with error ≤2/V per step. Clip each part to [−1,1] if necessary, which only decreases its distance from the true part. If the primitive error is e, after at most M powers the error is ≤M(e+2/V)(1+e)^M≤12M³/V≤1/T. Here M e≤4M³/V≤1/16. Negative phases are conjugates. The total phase work is O((a+b) log V), since the lengths grow geometrically.

## Fourier error and integer grids

Use the ordinary radix-two transform with the generated twiddles. A butterfly sends (u,v) to (u+w v,u−w v). It uses exact arithmetic on rational pairs, with no intermediate rounding. For a transform of t=2^l entries and inputs of maximum complex modulus A, either exact or approximate output has modulus ≤t² A, and the error between the two on the same inputs is ≤t² A/T. Indeed exact intermediate outputs at stage j are bounded by 2^j A. The approximate norm grows by a factor at most 3 per stage since |w|≤2. The maximum error starts at zero and satisfies E_{j+1}≤3 E_j+2^j A/T, giving E_j≤4^j A/T by induction. The same argument applies to the two-dimensional transform with r stages. Denominators gain one factor V per stage, so integer inputs produce component numerators on the common grid V^l. An unchanged term in a butterfly is multiplied by V on the numerator side.

Apply the approximate forward transform separately to each column of X^l and P^l. Multiplying a pair of outputs and summing with the specified signs gives a complex array Y^{sf} approximating F(y^{sf}), with denominator V^r. In modulus both exact and approximate arrays are bounded by U, and their pointwise difference by U/T. In detail a factor pair is bounded by a² J times b². Its error by telescoping is at most 2a²b²J/T. There are at most 2d terms. These inequalities concern the mathematical arrays, which need not be materialized for the individual lists.

Let C' be the cyclic convolution sum of the approximate Y arrays. Each entry of C or C' has magnitude ≤A₀=n(MU)^k. Each convolution coefficient has at most M^{k−1} summands per s. Telescoping the k factors in each shows |C−C'|≤k A₀/T entrywise. Recover C' exactly as described next. Applying the approximate backward transform to C' differs from G C in each component by at most M²(k+1)A₀/T=1/16. The transform error on C' contributes M² A₀/T. Applying exact G to the input difference contributes at most M² k A₀/T. Since G C=M^k z, the real part after division by M^k is within 1/16 of an integer. Recover it by comparisons against half-integers in [−n(2dJ)^k,n(2dJ)^k], using O(log(2n)+k log(2dJ)) comparisons and arithmetic per entry. Discard padded cells. This recovery is exact even after cancellation or when z is zero.

## Single-register polynomial evaluation and recovery

Set

  R = k(b−1)+1,     D = (k(a−1)+1) R,
  H = n (M U V^r)^k,       Z = 8 H.

An exponent αR+β for 0≤α<a, 0≤β<b encodes both axes. Sums of k such exponents have no carry between axes and are in [0,D−1]. In particular D≤k²M. Compute the integers Z^j up to j=D by successive multiplication in O(D) arithmetic. Use a pair of real registers for one complex integer. For each original column and l, form

  Xcode^l_j = Σ_α (V^{log₂ a} approxF_a(X^l_{:j})_α) Z^{αR},
  Pcode^l_j = Σ_β (V^{log₂ b} approxF_b(P^l_{:j})_β) Z^β.

Parenthesized coefficients are Gaussian integers, implemented by pairs of ordinary integers. Form Ycode^{sf} as the sum over j and l of e_{sfj} Xcode^l_j Pcode^l_j. These coefficients are exactly V^r Y^{sf}. Form one scalar code

  Σ_s Π_f Ycode^{sf}.

Its two components are evaluations at Z of integer polynomials. Each final coefficient is bounded by H in absolute value, since there are at most n M^k contributing terms with complex magnitudes at most (U V^r)^k. The codes are evaluated by ordinary multiplication, including ordinary multiplication and addition on the two components. No rounding or digit extraction is required as they are built.

Recover coefficients from degree D−1 down to zero. At degree j the total contribution of lower coefficients in units of Z^j is ≤H/(Z−1)<1/2. Binary search for the signed integer in [−H,H] by comparisons against half-integer multiples of Z^j. Subtract the recovered coefficient times Z^j and continue. This costs O(D log(2H)) arithmetic, including all zero coefficients. Exponent α'R+β' yields the linear convolution entry at (α',β'). Fold by adding to the group indices (α' mod a, β' mod b) and divide by V^{rk}, obtaining C' exactly. The indices can be maintained by short nested counters with wraparound. They are never computed from the integer contents of a register. Backward transforms can work on the folded integer numerators and postpone the common divisor V^{rk+r} until recovery.

## Cost and register lengths

Per query the forward transforms, column codes, signed list sums and products cost O(d(a+b) log(2M)+W+nk), in addition to phase generation and power tables. Recovery costs O(D log(2H)+M log(2M)+M log(2n)+Mk log(2dJ)) including the backward transform. Short integer indexing can be charged a further logarithmic factor. Since log V=O(k log(4md)) and log H=O(k² log²(4md)) under the input conditions, the costs are within the stated bound. The powers Z^D and all code intermediates have O(D log(2H)) bits. Indeed each partial product uses at most k factors, degree at most D−1 and coefficient bounds at most H, and a partial real or imaginary multiplication increases the absolute bound by at most a constant factor on the scalar integer operations. All uncoded Fourier numerators, denominators and comparisons obey the same coarse bit bound. This establishes the register estimate without algebraic or transcendental Fourier constants.

## Small case and limitation

For a length-four one-dimensional integer row y=(1,2,0,0), its negative-phase transform is (3,1−2i,−1,1+2i). The cyclic convolution of this vector with itself is (20,4−16i,−12,4+16i). The unnormalized positive-phase transform divided by 16 returns (1,4,0,0). Squaring the direct packed spatial polynomial 1+2Z would introduce the unwanted cross term 4Z. Fourier convolution moves the pointwise square into the correctly decoded algebra. The linear polynomial axis must still be padded before folding, or carry from the second axis can affect the first axis.

This is an exact-real arithmetic result. In a word RAM with logarithmic bit costs, the scalar code products and repeated comparisons need substantial extra time. No near-linear bit bound or finite-precision kernel follows.
