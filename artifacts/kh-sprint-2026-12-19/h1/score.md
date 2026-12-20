# A scalar score suffices, and even one such score can require many probe batches

This concerns the raw sign table in [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). This replaces the vector of all per-row answers in `scan.md` by a bounded scalar with a coarse additive tolerance. The reduction is conditional. It does not implement that scalar on arbitrary Hadamards at near-linear cost. The last section tests even the much narrower linear-exponent case against the query model in `hidden.md`.

## Primitive

Let A be a supplied d by d sign table, promised Hadamard. Write M=2md and L=ceil(log(64M)). A score has n=2m or 4m supplied labels i. For each label i and each matrix row p form

    P_ip = b_i + Σ_l (a_il z_ilp − c_il z_ilp²),   c_il ≥ 0.
    Q = (nd)^(−1) Σ_(i,p) exp(P_ip).

There are poly(L) statistics. In one statistic choose a common family of disjoint blocks of columns and set

    z_ilp = Σ_B φ(Σ_(j∈B) (U_ilj + V_ilj A_pj)).

The permitted functions are the identity, the square and the smooth cap
f(x)=η(1−exp(−x²/η)), η=1/(10⁴L⁴). Also allow half the difference of two cap statistics on the same blocks. Input arrays have ‖|U_il|+|V_il|‖₂ ≤ √(2L), and scalar coefficients are bounded by poly(L). The construction only uses scores with Q≤4, |P_ip|≤4L, and |z_ilp|≤poly(L). Return **only one number** within additive δ=1/poly(L) of Q. Rounding to a suitable grid of mesh δ is fine. Its informative output may have just O(log L) bits. The input arrays are exact reals in the model of `scan.md`. The reduction uses ordinary scalar statistics throughout.

If this promise problem has a deterministic algorithm taking O(md poly(L)) total work for all these calls individually, counting raw accesses and all setup, then H1 has a deterministic O(md poly(L)) algorithm. There are only poly(L) calls and O(md poly(L)) other work. The same conclusion applies to a charged data structure with that total setup and per-call guarantee. For m=1 the scores have just two or four labels. Constants below give a single sufficient tolerance, the minimum of three explicit inverse-polynomial quantities.

## The outer walk

Use the notation of `scan.md`, Section 3. Normalize each nonzero input row to u_i and take zero otherwise. Set λ=√(2 log(4md)), t_ij=tanh(λu_ij) for |λu_ij|<2 and zero otherwise. For a grid point s in the cube write, for r=(i,p,σ), σ=±1,

    W_r = Π_j(1+σ A_pj t_ij s_j),       F(s)=M^(−1)Σ_r W_r.

Use the exact product as an implicit weight. Its logarithm is a constant plus a linear statistic with coefficients atanh(σ t_ij s_j), by taking the two possible logs. The constant is (1/2)Σ_j log(1−t_ij² s_j²) in [−λ²/2,0], since cosh(x)≤exp(x²/2), and each coefficient has magnitude ≤λ|u_ij|. Thus F itself is a score. When F≤4 every log weight is at most log(4M). Pairing orientations shows that every log weight is at least −λ²−log(4M)≥−3L.

Keep the constants

    D=16L/η, C=ceil(λ exp(4)), B=2CD,
    K=ceil(10⁶ L B³), h=1/K, T=128 L K².

Begin at zero. At each step freeze endpoint coordinates and move every other coordinate by b h ξ_j, with a common orientation b=±1 and direction signs ξ. On live entries set c_rj=σ A_pj t_ij/(1+σ A_pj t_ij s_j) and use zero on frozen ones. Then c/C has the affine U+VA representation with |U_ij|+|V_ij|≤|u_ij|, by evaluating at the two possible signs. Define Z_r=Σ_j c_rj ξ_j and v_r=Σ_j c_rj². We show below how to choose ξ satisfying

    |Z_r|≤B/2,    M^(−1)Σ_r W_r(Z_r²−v_r)≤h C².                (1)

Maintain the combined potential

    F(s)+(1−h²)^(−step)(10d)^(−1) Σ_j(1−s_j²).

Initially it is 1.1. Assuming it is at most 1.5, the two proposed children have average at most the old potential plus 16h³B³. Indeed the survival term does not grow on average. The product multiplier is at most
1+b h Z_r+h²(Z_r²−v_r)/2+10h³B³, by the first Taylor inequality in `scan.md`, Section 3. For clarity, on |z|≤h the logarithm of Π_j(1+z c_rj ξ_j) has first three derivatives bounded by 2B,2B²,4B³ using |Z_r|≤B, v_r≤B², hB≤0.1. The product is at most exp(0.2), so Taylor's remainder is within 10h³B³. Average this bound using (1).

Each proposed F is therefore ≤4. Compare the two combined potentials using score errors δ≤h³, choosing the lower estimate. This costs at most 2δ beyond their average. The total rise is at most 18Th³B³≤128·18/10⁶. This proves the inductive 1.5 bound. Any single surviving live coordinate after T steps contributes ≥exp(128L)/(10dK)>1.5 since its distance from either endpoint is at least h and log K≤32L. Thus s is a sign mask.

Finally, exp(λσ A_pj u_ij s_j)≤exp(λ² u_ij²/2)(1+σ A_pj t_ij s_j). This follows by factoring out cosh on retained coordinates and by |λu_ij|≤λ²u_ij²/2 on the others. Since every W_r≤1.5M<4md, multiplying proves the H1 peak on all original rows.

## A direction from scalar comparisons

Put a=c/C. Merge singleton coordinates in a balanced binary tree padded by zeros, carrying one sign ξ_j per coordinate. There are at most 2L levels. For signed block sums y_rB=Σ_(j∈B) a_rj ξ_j let

    Φ_r=Σ_B f(y_rB),         E_r=Σ_B y_rB².

Initially Φ_r≤E_r≤1. Maintain Φ_r≤2 at every completed level. For a sibling pair with values x,y put μ=(f(x+y)+f(x−y))/2 and v=(f(x+y)−f(x−y))/2. As a function of the square, the cap is increasing, concave, zero at zero, subadditive, and bounded by η. Consequently μ≤f(x)+f(y), |v|≤μ and |v|≤η/2. In the matrix of v over pairs each row has ℓ₁ norm ≤2 and squared norm ≤η. The rough signer below returns relative signs τ with |Σ_pair v_r,pair τ_pair|≤1/(2L) in each row. Reversing all relative signs preserves this bound. Both proposed orientations thus raise Φ_r by ≤1/(2L), proving the invariant.

All proposed block magnitudes are ≤D. To see it, set e(x)=max(0,|x|−1). Then

    e(x±y)≤e(x)+e(y)+(2/η)(f(x)+f(y)).

If |x|,|y|≤1/2 the left side is zero. Otherwise one cap exceeds η/2 and e(x±y)≤e(x)+e(y)+1. The excess sum rises from zero by at most 4/η per level. This gives the magnitude bound. Since f(y)≥(1−exp(−1)) min(y²,η), both proposed E_r are bounded by R=4D²/η.

Choose between the orientations by estimating

    Q_±=M^(−1)Σ_r exp(log W_r + α E_r(±)/R),     α=h/(100 R L).

These are scores with one linear and one block-square statistic, Q≤1.5 exp(α)≤4, and |P|≤4L. Their linear terms in α are (α/R) times the desired weighted energies. For 0≤z≤1, 0≤exp(z)−1−z≤z². Choosing the smaller estimate, δ≤α²/2, puts the new weighted energy M^(−1)Σ W_r E_r at most (R/α)(2δ+1.5α²)≤3Rα above the average of the two proposed energies. That average equals the previous energy by cancellation. Over ≤2L levels this costs at most h. At the root multiply by C² to get (1) including the magnitude bound.

## Rough signing without a vector of answers

Follow the hashing in `walk_all.md`, Section 2. For completeness take the least prime q≥ceil(10⁴ L⁴ ceil(log₂(8d+1))). It is at most twice that lower bound. For the N≤d pair indices use the q hashes given by evaluating their binary digit polynomials modulo q, one hash per field point. Each has q bins. Two distinct indices collide in at most an η fraction by the polynomial root bound. Trial division and all assignments take O(d poly(L)) work.

Write V for the matrix of v over pairs. Start y=0, cycle through the hashes for T₀=12L q² steps, freezing endpoint coordinates. In one step move every live coordinate by ±1/q using one common sign per bin. At each bin let z_r denote the sum of the corresponding live v entries in row r. It is half the difference of two cap statistics, joining each selected sibling pair with its relative sign first positive then negative. Number every bin across the entire walk consecutively, using z_rj and b_j for the j-th bin sum and decision. The processed exponential terms are

    exp(ρθ Σ_(processed j) b_j z_rj/q − θ² Σ_(processed j) z_rj²/(2q²)),   ρ=±1, θ=4L².

They are scores over 2M terms, with diagonal nonpositive quadratic part. On average over the two new signs each exponential does not increase, by cosh(x)≤exp(x²/2). Use the sum of exponentials plus the survival term (1−1/q²)^(−step) Σ_k(1−y_k²), all divided by M. During a step scale each coordinate's survival term up to the new step only when its bin is processed. This makes the conditional-average bound valid at each bin. Frozen and empty bins cause no problem. Each actual conditional comparison uses the score multiplied by two, plus the known survival term.

The initial combined potential is ≤3−1/2 since N≤d≤M/2. While it is ≤3 each child potential is ≤6 and each score ≤3. Choosing the lower estimate with δ≤1/(100 T₀ q) adds at most 4δ per decision. Hence the potential stays ≤3. To check the exponent promise, every prefix of the walk satisfies

    Σ_(processed j) z_rj²/q² ≤ (T₀/q²)(Σ_k v_rk²+η(Σ_k|v_rk|)²) ≤ 144Lη.

This follows by expanding absolute cross terms, dropping the live restrictions, and counting collisions over the full cycles. Pairing ρ=±1 thus bounds either exponent below by −log(6M)−θ²·144Lη≥−4L and above by log(6M). Each statistic has magnitude ≤2. Any live coordinate at the end would contribute ≥exp(12L)/(qM)>3. Both final exponential bounds give

    |(V y)_r| ≤ log(3M)/θ + θ·144Lη/2 < 1/(2L).

Take τ=y. Previous bin assignments and the current relative signs are stored directly. The score inputs can be regenerated for every decision in O(md poly(L)) work, since there are only T₀q=poly(L) bins, using the corresponding live sets at their own steps. The oracle tolerance can be the minimum of h³, α²/2 and 1/(100T₀q). No decision recovers an individual output cell.

## Even a linear exponent score has a batch obstruction

Here d is a power of two, m=1, t=d/2, λ=√(2 log(4d)), and u is the normalized indicator of the fixed active set of `hidden.md`. Consider

    F(A) = d^(−1) Σ_p cosh(λ(Au)_p) / cosh(λ/√t)^t.

This is the two-label linear case with exponents ±λ(Au)_p−t log cosh(λ/√t). Distinguishing F≤1 from 2≤F≤4, even promised one of these cases, needs the same batch bound as `hidden.md`. For r≥1 batches and overhead J=2^ℓ for an integer ℓ≥0, put T'=2^r−1. If

    (16J)^T' < √d/(2√log(4d)),

then dJ probes do not suffice. The proof allows unlimited computation. The known column tree is retained. The fixed first-positive-row promise is dropped.

Use the sizes, candidate blocks, active-set recursion and physical row labelling of `hidden.md`. Each current node of size N has P=8(dJ/N) blocks of size 2h, h=N²/(16dJ). The first half of the blocks are candidates, each with just the columns (j,0) active for j active at the child. At most N/4 probes of the present projected batch meet a selected candidate block c*. Assign every physical row meeting that block to the w=0 half. The local factor for c* takes the form

    U[(0,a),(j,e)] = X[a,j],   U[(1,a),(j,e)] = (−1)^e B[a,j],

with X a column-signed Walsh matrix and B an entirely unrestricted recursive child. In all other blocks use independently column-signed Walsh matrices. The outer factor W_P[b,c] is unchanged. The signs just introduced retain the Hadamard property, the tree and the independence of this batch's replies from B.

For each root cell (p,σ), σ=±1, form the product of

    1+σ A_pj tanh(λ/√t)

over currently determined active entries of row p. The mean over the 2d products starts at one. At a new stage temporarily choose the signs of every newly resolved block column and every column of X independently uniformly. For a fixed root row, newly determined active positions correspond to distinct signed columns. This holds in X because only e=0 is active in the candidate block, and it persists through every ancestor by the same rule. Each targeted ancestor row reads a single child row, possibly with a fixed multiplier. Old replies contain no entry in the unresolved subproblem. Thus expectation of each new product equals its preceding value. Correlation between different root rows is immaterial. Fix signs keeping the mean at most one before answering the current batch. At any prefix one could use random terminal Walsh column signs in the remaining child in the same way and fix a low-score choice. Thus every prefix has a completion in the promise. Do this at the terminal stage. The completed mean is exactly F(A).

After r stages the terminal size is N_r=d/(16J)^T' > 2√(d log(4d)). At the target specified by `hidden.md`, the N_r/2 active terminal signs each control one distinct active term. Choose them to align with the other terms. This gives |(Au)_p|>λ and hence

    F(A) > exp(λ²)/(2d exp(λ²/2)) = 2.

Both completions preserve every reply. Along a path of single terminal column sign flips between them, each root row changes at most one active term per flip. Thus successive scores differ by at most a factor exp(2λ/√t)≤2 for all sufficiently large d. At the first crossing of 2 the score lies in [2,4]. Both promised inputs then have |P_ip|≤4L by the paired exponent bounds above. No excessive rescaling, tiny tolerance or high-precision answer is required for this obstruction.

Taking the largest permitted dyadic J gives the Ω_r(d^(1+1/(2T')) / log(d)^(1/(2T'))) lower bound for every fixed r, and an Ω(log log d) batch requirement for any d polylog d budget. Fully adaptive access on these very same witnesses remains easy by [tree recovery](tree.md). The hard score belongs to the primitive's domain. The proof does not require the signing walk to visit it.

Run `python3 -B check_score.py` for a single-batch example with d=16384, h=1024 and diagonal probes. The support follows the recursion with P=8. In lexicographic row order (w,a) and column order (j,e) the local Walsh signs before modulation are W_h[a,j] (−1)^(we). This chooses the row order so w couples to the last column bit. In blocks 0 through 3 take the bent signs on the low eight child bits times the two-bit bent sign of the block. In blocks 4 through 6 take the ten-bit child bent signs, modulating by the last column bit only in block 6. Changing 132 negative signs in the hidden child gives unnormalized peak 392 instead of 192 and score about 2.051 instead of 0.012. The script uses exact integer Walsh sums and 50-digit decimal evaluation of the score. It illustrates the scalar lower bound, without simulating the large-constant sign walk.
