# Bounded-score threshold retrieval with an arbitrary exact reference

Fix the finite BF16 format, including subnormals, fixed query/key dimension, fixed value dimension and a bounded number of shared heads. All operands must be finite. Let the cache have n ≥ 2 rows. Buy one arbitrary row, indexed 0, as an exact window. For each head let s_i = q·k_i / √d and w_i = exp(s_i−s_0). This gives w_0 = 1. Define D = Σw_i, N = Σw_i v_i, Q = Σw_i ||v_i||², o = N/D and M = √(Q/D). The normalized attention and its original weighted value energy are independent of the choice of reference.

The writer keeps the coordinate extrema of the original keys, an outward value norm bound V ≥ max ||v_i||, and the exact unweighted energy S = Σ||v_i||². An exact BF16 value sum of squares is an integer on the 2⁻²⁶⁶ lattice. It needs O(log n) bits in addition to a format-dependent constant. The extrema and V have fixed size. A versioned header can be appended for each committed prefix, with no rewrite or reread of a historical row. Its per-publication writes are O(d + log n) bits at fixed format. Only the current header is needed at query time. One header per row kept forever costs O(n log n) bits, or O(d + log n) live bits if historical snapshots can be released. The raw cache remains append-only and costs its separate linear storage. The append calculation uses each newly arriving K and V exactly once. It can reuse the normal append operands or charge a separate read of each.

The header, q and raw reference give certified dyadic 0 < a_h ≤ w_hi ≤ B_h across the cache. A signed-coordinate interval dot followed by an outward square root and exponential suffices. Pick a power of two beyond each bound with ample slack or use checked finite dyadics. The group may use its largest B_h for a common threshold. Bounds may condition on all mark-independent inputs, including this query, the prefix length and all append metadata. The root can be loose. A construction for which the certified ratio B_h/a_h is bounded uniformly in n has the quantitative guarantee below. Large realized logits or loose caps can make the guarantee useless at native lengths. Even if all mathematical logits are bounded at finite BF16 width, this alone does not promise small constants for an arbitrary cheap upper.

Define the deterministic floors and upper

    D⁻ = a_h n,  D⁺ = B_h n,  Q⁻ = a_h S,
    C⁻ = √(D⁻Q⁻),   M⁻ = √(Q⁻/D⁺).

Use exact zero if S = 0. The guarantee for positive energy can alternatively use tighter sound paid floors in place of these.

## Exact sample and bit cost

After buying the header, choose a monotone finite dyadic grid 0 < t_0 < ... < t_{J−1} ≤ 1 independently of the current marks and let τ_hj = B_h/t_j. All pool rows satisfy w_i ≤ τ_hj. For independent ideal uniform U_i, shared across the heads and reused at every level of this query,

    I_hij = 1{U_i ≤ t_j w_hi/B_h}.

A row that hits any head by j belongs to {U_i ≤ t_j}. Emit these eligible addresses by geometric gaps, without visiting the skipped addresses. Given eligible membership, draw a conditional uniform on (0,t_j) per eligible address and reuse it for all its comparisons. Ineligible coordinates can be completed independently with uniforms on (t_j,1). This proves the full joint ideal row-mark law, not only its marginal inclusion probabilities. One can materialize the eligible list at the fixed last horizon. For a progressive implementation, conditional on the old list with old threshold s, the other addresses have independent marks uniform on (s,1). Geometric gaps with parameter (t−s)/(1−s) yield the new addresses in the complement. Map sorted complement ranks past the old sorted list in time linear in the two sparse list sizes. Draw their conditional marks on (s,t), keep the old marks, and revisit the old candidate comparisons at the new level. This realizes the same full tape under arbitrary per-head stops. Each new query must have fresh independent bits conditional on past queries and outputs.

The ideal comparison can use exact BF16 dot numerators and directed intervals for exp or log. A bit-prefix comparison with the same conditional stream terminates almost surely. There are finitely many fixed heads and levels. Against fixed normalized thresholds the probability that b conditional random bits still straddle a cut is at most O(HJ 2⁻ᵇ) if the similarly refined arithmetic interval has width O(2⁻ᵇ). When a proposed mark is exactly on an external finite tape cutoff, keep the stated inclusive convention. For algebraic scores and rational τU, exp(α) = τU for algebraic α can occur only at α=0, τU=1, by Hermite–Lindemann. This case can also be resolved symbolically before refining. For a gap from a dyadic or rational probability p, binary search against the survival powers (1−p)^g using directed fixed-point repeated squaring. With b ≥ 4 log₂(n+1)+O(1), each power interval has width O(n 2⁻ᵇ) including the rounded input base. Union over all at most n+1 cutpoints makes initial ambiguity O(n² 2⁻ᵇ). Refining the same prefix yields O(log n) expected bits and polylogarithmic arithmetic per address. This is an addressed bit-RAM claim with O(log n)-bit row IDs. The seeded fixture is a reproducible tape.

If canonical weights w*_hi = exp(s_hi−max_i s_hi) are used, the masks above are exactly the canonical PPS masks at τ*_hj = exp(s_h0−max_i s_hi) τ_hj. The canonical effective threshold is mark-independent. The new grid's numerical values and stopping test differ from Li's original normalized grid. A canonical maximum can be obtained from the same coordinate extrema in the axis-query example below. No such maximum is needed for the general theorem. Zero missed sampled HT mass holds through every sparse emitted level.

## Group certificate for the actual FP32 word

Condition on the full fixed cache, query and mark-independent grid. Write Z_D = hatD−D and Z_N = hatN−N where

    hatD = 1 + τ Σ_pool I,     hatN = v_0 + τ Σ_pool I v_i,
    z = hatN/hatD.

Fix δ in (0,1), let L ≥ log(4HJ/δ), and put

    r_j = √(2 τ_hj n B_h L) + (2/3) τ_hj L.

The scalar denominator difference is a sum of independent mean-zero terms bounded by τ, with sum of squared norms in expectation ≤ τ Σw_i ≤ τ n B_h. The analogous vector increments are bounded by Vτ and have total squared norm in expectation ≤ V²τ nB_h. The Hilbert Bennett bound given in the repository's artifacts/kv-bridge/proof.md, followed by h(x) ≥ x²/[2(1+x/3)], bounds the two-sided tails beyond r_j and V r_j, respectively, by 2 exp(−L) each. Union over all heads and levels yields simultaneous coverage ≥ 1−δ. The identity D(z−o) = Z_N−z Z_D gives the entirely paid radius

    γ_j = (V+||z||) r_j / C⁻ ≥ ||z−o|| / M

on that event. No independence across heads or levels enters the proof. The retained row, exact integer BF16 sums and dyadic τ make the sampled z exactly rational. Its coordinatewise nearest finite FP32 vector x can be constructed with integer rounding and ties-to-even and hence checked without an unresolved midpoint.

For actual x, the direct gate is γ_j + e/M⁻ with e ≥ ||x−z||. A second gate handles very small original energies. Put κ = 2^(−17/2) < 0.002763. The true dense mean coordinate o_l lies within the finite BF16 range. On the normal FP32 range, nearest rounding error² ≤ 2⁻⁴⁸ o_l² ≤ 2⁻⁴⁸ Σ(w_i/D) v_il². Below that range, zero is a candidate word, and half the FP32 subnormal spacing is 2⁻¹⁵⁰. Thus the error² is at most 2⁻¹⁵⁰ |o_l|. A nonzero BF16 coordinate has magnitude at least 2⁻¹³³, so |o_l| ≤ Σ(w_i/D)|v_il| ≤ 2¹³³ Σ(w_i/D) v_il². Adding squared errors gives ||RN32(o)−o|| ≤ κ M, including ties and cancellation. Since x=RN32(z) is a nearest point of the product FP32 grid,

    ||x−o|| ≤ ||x−z|| + ||z−o||
             ≤ ||RN32(o)−z|| + ||z−o||
             ≤ κ M + 2||z−o||.

Hence the reader can issue x when the upward checked minimum of its two bounds,

    min(γ_j + e/M⁻,  κ + 2γ_j),

is at most 1/20. The actual bits matter. The second lane requires a checked nearest word of z. An arbitrary nominal word can use just the first lane. All square root, logarithm and division bounds can round outward and the threshold schedule must reserve strict slack for their finite implementation. For example use the rational upper 3/1000 for κ and choose γ < 1/50, leaving margin 7/1000. A dense fallback can likewise approximate o by a dyadic within 0.001 M⁻ and round that approximation to FP32, with emitted error ≤ (κ+0.002)M. This construction never needs an exact dense-midpoint decision.

## Query cost, fallback and scope

Let k_j = n t_j. Since ||z|| ≤ V, the all-outcome upper is

    γ_j ≤ [2 VB_h/(a_h √(S/n))] [√(2L/k_j) + 2L/(3k_j)].

For d,H,J,δ fixed, bounded V and B_h/a_h, and S/n bounded below by a positive constant, pick a sufficiently large K independent of n so that this is strictly below 1/50 for k_j ≥ K. The same hypothesis follows from a uniformly positive original RMS since M_h² ≤ (B_h/a_h)(S/n). For all large n one may take t_{J−1} = 2^{−floor(log₂(n/K))}. It obeys K ≤ n t_{J−1} < 2K and can be preceded by finitely many smaller dyadic levels. Equivalently the caller can calculate K from its paid pre-mark ratios with ample slack and condition on the resulting finite schedule. The final check then passes for every sample on the covered input family. A sparse success still carries a probabilistic statement, since the numerator and denominator concentration event can fail.

The eligible count through the final horizon is Binomial(n−1,t_{J−1}), even for a reader that ends earlier. Its mean μ ≤ 2K. A hard budget of A = ceil(max(4μ,8 log(n+1))) raw candidate addresses makes P(X>A) ≤ (e μ/A)^A ≤ (n+1)⁻³, using 8(log 4−1)>3. If the next address exhausts the cap, use the paid dense completion and charge all earlier sparse reads. The dense charge is O(n) rows on this branch, hence O(n⁻²) expected additional rows. Expected addressed K+V row payload is O(1). Header counts, working IDs, gap bits and bit operations have logarithmic or polylogarithmic n-dependence. The constants can be large. If a uniform fixed-seed final gate has not been proved, a final K=C log n level with failure ≤ n⁻³ gives O(log n) rather than O(1) expected payload. Per-call confidence alone supplies no such fallback expectation.

With r distinct original addresses read, the ordinary attention mass on those rows is at most B_h r/(a_h n). In the diffuse growing regime, expected ordinary mass on unopened rows tends to one. Deterministically retaining 1−η of ordinary mass needs at least (1−η)a_h n/B_h rows. The root can always bound each unopened interval of length m by mB_h in its reference units. Those additive upper bounds do not give a small ordinary missed fraction here. No p95 comparison on real decoder traces follows from the theorem. A fixed canonical grid with top τ=1 admits at least n exp(−range) expected hits in the pool up to the window correction. Changing the numerical grid is essential to this diffuse construction.

## Other exact windows, a paid regional forest and finite mark words

For a fixed nonempty exact window, include every window term exactly in hatN and hatD. All concentration increments are still pool increments. Because the exact suffix can contain transcendental weights, compute a dyadic z' within ηM⁻ of z using directed enclosures. The known positive window lower bound ensures convergence. Coordinatewise clipping to the original BF16 coordinate range cannot increase distance to z. Emit x=RN32(z'); the robust lane κ+2(γ_j+η) remains valid. The direct lane can use e ≥ ||x−z|| for any generated word. For a mark-independent center c, such as a checked window center, the numerator difference can be centered. Let Z_c=hatN−N−c(hatD−D) and let r_c,r_D cover ||Z_c|| and |Z_D|. A sound population proxy is τ Σ_T b_hT Σ_{i∈T}||v_i−c||² for disjoint pool tiles T and certified weight upper b_hT; a cap τ max_pool||v_i−c|| bounds increments. The fixed-input Bernstein proof then gives

    γ_j = [r_c + ||z−c|| r_D]/C⁻.

The actual residual variant uses [||hatD x−hatN||+r_c+||x−c|| r_D]/C⁻. On the same simultaneous event its first summand can be bounded instead by min(its raw upper, (D⁺+r_D)e). This prevents a huge sample count from making the direct residual check fail solely on amplified word rounding. Without this correction or the sample-ratio lanes, a normal numerical margin and final k=C log n suffice when r, the step-count cap and numerical precision ensure the final test passes on hatD ≤ 2D⁺, since P(hatD>2D⁺) ≤ exp(−c k). One can obtain this last bound directly from the scalar upper tail with μ ≤ n B_h/τ, setting k = n B_h/τ and C large enough. A bounded proof for any one BF16 window must also bound r_c and the mark-independent center. A center in the convex hull of bounded values has norm at most V. If midpoint computation uses directed arithmetic, pay its enclosing error separately. A region-wise proposal with envelope t b_hT/B_h can improve constants on native rows. Charge every region record opened and keep the prepaid frontier small enough for the stated sparse bound.

For b-bit midpoint, left-endpoint or right-endpoint dyadic marks obtained by quantizing one independent uniform per row, a single fixed scalar threshold disagrees with its ideal inclusion in at most one cell. The probability of any difference anywhere through the mark-independent horizon is ≤ H(n−1)J 2⁻ᵇ. Add this term to the ideal coverage allocation. Setting b ≥ ceil(log₂(2H(n−1)J/δ)) and using δ/2 for concentration certifies the same overall δ. If the upper thresholds are representable in the midpoint/right-endpoint scheme, the dyadic eligible list can still be generated exactly via geometric gaps and a conditional integer code instead of a continuous mark. For a left-endpoint inclusive code at a dyadic grid point, the envelope probability must include the zero cell and possible equality, or use a strict inequality with its declared convention. A fixed finite word tape has a genuine large-n boundary. A deterministic seeded replay makes no claim about PRNG independence.

## Finite BF16 replay and a sharp numerical boundary

The standard-library fixture uses one physical append-only key file and one physical append-only value file, with 128 BF16 coordinates per row. It publishes immutable 768-byte headers at the three measured prefix lengths. After a single zero-key reference row with value e₁₆, the first two key coordinates cycle through {-1,0,+1}² in both phases. Four heads have queries +e₀, −e₀, +e₁ and −e₁. A row with nonzero first key coordinate a has value ae₁₆, and a zero first coordinate has value ±e₁₇ with the phase determining the sign. All other coordinates vanish. Rows of both value signs occur throughout the stream, the reference is an ordinary interior key, and the weighted target changes by head. The extrema also determine the exact per-head canonical maximum 1/√128 on this fixture. Sampling uses the reference shift and a deliberately rounded B=9/8. Every w lies between a=7/8 and B. The original weighted RMS is one.

The four public sample-budget targets are 1,024, 4,096, 16,384 and 65,536. Set t_j to the target divided by the number of pool rows. L=8 exceeds log(4HJ/0.05). The last target makes the direct gate pass on every outcome in this particular family. Indeed its worst-case γ ≤ 2(9/7)[√(16/65,536)+16/(3·65,536)] < 0.041. A coordinatewise nearest FP32 word differs from a vector of norm ≤1 by at most 2⁻²⁴+√128·2⁻¹⁵⁰, and M⁻ ≥ √(7/9). This proves the fixed final target is sufficient on all larger dyadic-prefix snapshots of this same append stream, independent of the three seeds.

| Visible rows | Raw K rows | Raw V rows | K bytes with header | V bytes | Largest issued bound | Largest observed error | Ordinary mass on unopened K |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 65,537 | 16,487 | 15,866 | 4,221,440 | 4,061,696 | 4.307% | 0.380% | 74.84–74.85% |
| 131,073 | 16,388 | 15,777 | 4,196,096 | 4,038,912 | 4.325% | 1.359% | 87.49–87.51% |
| 262,145 | 16,298 | 15,694 | 4,173,056 | 4,017,664 | 4.310% | 0.811% | 93.77–93.79% |

All twelve head calls issued at zero-based level 2. The exact sparse gates use outward rational square-root bounds and the actual ties-to-even word. The dense observer measures original RMS error after the decision. Rechecking every paid candidate at higher precision reproduces every observed mask, and the conditional high band rules out each remaining row. Each snapshot has a distinct fixed seed. A forced 11-candidate cap at the first prefix bought 3,840 K bytes and 256 V bytes before the complete reread of 16,777,472 K bytes and the same number of V bytes. That branch emitted four checked dense words with maximum recorded relative bound 9.13 × 10⁻¹⁰. The three headers cost 2,304 bytes to publish, in addition to the original K and V streams of 67,109,120 bytes each through the largest prefix. These are backing payload counts with query-local staging. They do not measure device transactions or execution latency.

The dense rounding constant κ is sharp when BF16 subnormals are allowed. Take 2¹⁷ equal-logit rows and place the smallest positive BF16 value, 2⁻¹³³, in one coordinate of a single row, with all other values zero. The true mean coordinate is 2⁻¹⁵⁰, exactly halfway to the smallest positive FP32 number. Ties-to-even emits zero. The weighted RMS is 2⁻¹⁴¹⋅⁵ and the squared relative error is 2⁻¹⁷. This also illustrates why an undifferentiated relative FP32 error bound about a tiny normal-scale output would fail.

Run `rtk proxy python3 -B fixture.py output.json` with Python 3.9 or later. The numerical replay uses only the standard library and temporary BF16 backing files. The source SHA-256 is `a4416e12c3b7ab997f9814aa11fb22bca3a6018b98be427c6921544cc79aa987` and the checked receipt SHA-256 is `bc98b32dc777b7e897b24ae4b206b61dd30cc8b50af2309bde63c300dd2b858d`.

Li's Section 4 gives the threshold law and Appendix F.3 permits a grid determined before the current perturbations. [Li, Section 4](https://arxiv.org/html/2610.24991v1#S4) and [Appendix F.3](https://arxiv.org/html/2610.24991v1#A6.SS3)
