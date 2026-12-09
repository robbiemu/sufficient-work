# A finite Fourier summary for the omitted softmax total

The two development calls use 65,536 two-byte complex coefficients per head. A Fourier coefficient aggregates all 57,256 rows outside a deterministic prefill mask. The reader purchases none of their row codes or K/V words. It buys 7,768 retained sealed keys, every sealed key appended since the prefill, and the exact suffix. The matched native comparison uses the original 128-byte transfer line, query-local retention and the original shared Li clocks and stopping grid. The rank mask, kernel and calibration were developed on the two named 64K endpoints. The fixed policy is evaluated independently on the three-length RULER-only calibration and on the two interior seal boundaries. The population under test in every case is SmolLM3 PG-19 layer 17, KV group 0.

## Publication

At the first seal, score the available keys with four independent RULER mean directions transported to each of the two scheduled query positions. Weight head zero twice in the ranking relative to the common row-zero witness. Keep the best 7,000 rows for each phase. For each head, form a center and positive transform from the anchor-weighted first-mask complement key covariance and externally calibrated query covariance. Score the remaining rows by their largest normalized Fourier weight at these four heads and include the top 768 more rows. This selection precedes every random coefficient and original mark. Both phase-specific masks and profiles are constructed on the same cold keys. Each additional 128-row run in the measured three-seal window stays exact.

Write the scaled live query as q, the stored anchor and center as a,c, and the matrix as M. Write x=k−c and select angular coordinates z with each component an integer times 2π/4096 near the corresponding component of Mᵀx. The publisher verifies the component rounding error is at most π/4096+5×10⁻⁷ and bounds every ‖x‖∞ by a stored scalar. Upward dyadic integer weights Bᵢ with a common scale β satisfy βBᵢ ≥ exp(aᵀkᵢ+‖zᵢ‖²/2). Their total S is exact. The normalized integers αᵢ=Bᵢ/S define a probability distribution at publication. The physical stage stores binary32 a,c,M and the scalar fields and field coefficients in 69,760 charged bytes per head.

For a finite frequency ω, define F(ω)=Σ αᵢ exp(iωᵀzᵢ). Compute its real and imaginary parts and independently stochastic-round each to an int8 multiple of 1/127. Each original coefficient is in the unit disk. Ties and finite digits add a bounded conditional mean error. The ledger buys both signed bytes for each frequency and stores the publication seed in the header.

## Why one small root can cover a whole complement

Each coordinate of ω is the sum of four independent digits with probability 3/4 on zero and 1/8 on each of ±1. Its characteristic function is ψ(t)=((3+cos t)/4)⁴. For every real t, ψ(t)≥exp(−t²/2). On [0,π] the logarithmic derivative of (2+cos t)exp(t²/6)/3 has the sign of t(2+cos t)−3sin t. The derivative of this last expression is 2−2cos t−t sin t≥0 since 2tan(t/2)≥t. Outside this interval the Gaussian is at most 1/3 and (2+cos t)/3 is at least 1/3. Evenness and weighted arithmetic–geometric mean, applied to (3+cos t)/4 as a 1/4,3/4 mixture of 1 and (2+cos t)/3, give the claim.

At query time solve for a possible u in q−a≈Mu and round u to integer multiples of 2π/2²⁰. Using the serialized operands, compute the residual R from the directed component bounds so that every (q−a)ᵀxᵢ ≤ uᵀzᵢ+R. For the paid pivot lower p, purchase an upward bound

    C ≥ βS exp((q−a)ᵀc−p+R+‖u‖²/2).

Independence across the 128 coordinates gives

    Σ exp(qᵀkᵢ−p) ≤ C Σ αᵢ exp(−‖zᵢ−u‖²/2)
                    ≤ C E Re[F(ω) exp(−iωᵀu)].

For one scalar coordinate u=1 and z=0, the finite characteristic gives a multiplicative factor exp(1/2)((3+cos 1)/4)⁴ above the true unit weight. At u=2π the finite characteristic is one and the same factor is exp(2π²). Additional frequency samples can reduce statistical noise while leaving that periodic bias. The dense fallback also covers poorly aligned phases.

## Two separate confidence calculations

For fixed keys, let ν=E|F|². Draw 2²⁰ independent ordered pairs of rows with replacement under the exact integer probabilities α. The positive observation Πⱼψ(zᵢⱼ−zₖⱼ) is in [0,1] and has expectation ν. A one-sided Chernoff inequality for bounded nonnegative observations gives sample mean ≥ν−√(2ν log(2000)/n) except with probability 1/2000. The writer inverts this quadratic with an upper sample sum and a conservative bound log(2000)<7.601. It stores only the resulting upper on ν. This is a separate offline publication audit. The program uses seeded integer-rank samples for its reproducible realization. The probabilistic statement requires independently uniform input ranks from the declared finite population.

Take 66 independent degree-eleven polynomials over GF(2³²), with independent uniform coefficients. Evaluate each at the unsigned frequency address. The first 64 field outputs provide disjoint 3-bit digits for all 128 coordinates. Two more fields provide the two quantizer coins. The full vector is twelve-wise independent across distinct addresses by the Vandermonde property. It costs 3,168 seed bytes per head and supports up to 2³² frequency addresses. The SHAKE-derived fixed seeds instantiate the recorded examples. The theorem requires uniform field coefficients independent of the fixed inputs, mask, offline audit and original Li marks.

Let X be the actual quantized complex projection onto the live phase. Conditional rounding variance adds at most 1/(2×127²) to the second complex moment. The small deterministic and finite-grid errors in the implementation add another 10⁻⁸ to the variance cap v and at most 3×10⁻⁹ to the upper bound on the mean. The supported complex magnitude is at most 1+√2/127+10⁻⁹. The unquantized projected mean is in [0,1], since it is the weighted positive characteristic. A centered observation has magnitude at most 2.1.

For N frequencies, every moment through degree twelve of their centered sum agrees with the fully independent analogue. For j≥2 the absolute jth moment of a single centered observation is at most v L^(j−2), L=2.1. The positive coefficient majorant for the independent sum's exponential generating function is exp(Nv(exp(Lt)−1−Lt)/L²). For any nonnegative shift s, its first twelve coefficients therefore upper-bound the expansion of E(s+N(EX−mean X))¹². The reader searches for a shift and radius t and verifies in exact rational arithmetic that this upper moment is at most (s+Nt)¹²/500. Shifted Markov gives failure probability at most 1/500. It multiplies the upper sample mean, bias and t by the directed C. Independence is used once at the fixed frequency horizon. Choosing a horizon by the observed coefficients needs separate risk accounting.

A root cap below one proves that every omitted score is below the bought winning score at that head. The exact dot products over the retained rows and suffix consequently establish the original canonical pivot, including ties within that purchased set. The old retained-word gate and full-grid omitted HT/count bounds then run on the original marks. The risks are 0.0005 for the offline second moment, 0.002 for the finite frequency estimate, 0.0075 for missed original HT/count at every grid level, and 0.04 for the retained FP32 word. Their sum is 0.05 per fixed exogenous head, policy and call. A shared four-head or cross-call simultaneous 95% assertion would require its own allocation. Actual ordinary fractions use B/(B+D_retained,lower). Dense verification is separate from serving.

## Reads and publication

The core uses 15,616 bytes of aligned uint16 addresses. The two-byte Fourier coefficients for one phase occupy 524,288 bytes, and its four headers occupy 279,040 bytes. One 128-byte descriptor is purchased per visible run. The common V-norm line costs 128 bytes. The consumer separately charges original K and the union of all sampled V and suffix V. A failed phase pays for original dense K and V, reusing any purchased raw rows and preserving the sunk root bill.

The two-phase 64K prefill publishes 1,638,144 bytes of aligned metadata excluding the common V norm. Each new measured run contributes one 128-byte append descriptor and a new norm line. It retains the incoming original K/V stream, with 16,646,144 bytes of sealed direct K at prefill. The root writer forms 30,018,633,728 row-frequency pairs across its eight head/phase reports, about 3,842,385,117,184 coordinate products, in addition to ranking, transforms and 8,388,608 audited row pairs. The standalone reference reads and stages the cold key operand separately for each of two phases. Its temporary double key arrays and feature tiles are extra working memory. Even granting an ideal fused writer and zero temporary transfer, publication plus the two measurements loses to the split layout. The reader regenerates 190,316,544 field multiplications per four-head query. Backing-byte savings do not establish faster execution. Higher feature counts or larger root rebuilds alter the space and work.

Fourier coefficient count is fixed in this test. It is numerically comparable to the number of native rows, and every paid coefficient is visited. The published aggregate removes fine-code and raw reads from the 57,256-row complement. A width fixed by policy does not imply that future live queries meet the error tolerance. The present adaptive algorithm can pay a dense replacement on an entire query. Its twelve-wise tail is a finite-moment bound, and the measured calls do not establish a vanishing fallback probability or a native sublinear asymptotic. Retaining arbitrarily many new rows without refreshing a root would create growing raw traffic.

## Reproduction

Use the exact evidence worktree, Python environment and authenticated SmolLM3 archives from the original finite-dither replay. Export K_ROOT_REPO, K_ROOT_RAW (the raw/smollm3 directory), K_ROOT_CONFIG and K_SMOLLM3_CONFIG pointing to the pinned model configuration, and one-thread BLAS settings. Run from the evidence worktree.

~~~sh
rtk proxy "$PY" -B "$PACK/run.py" --length 65536 --cal all --four-calls --out "$OUT/development"
rtk proxy "$PY" -B "$PACK/run.py" --length 16384 --cal ruler --four-calls --out "$OUT/ruler16"
rtk proxy "$PY" -B "$PACK/run.py" --length 32768 --cal ruler --four-calls --out "$OUT/ruler32"
rtk proxy "$PY" -B "$PACK/run.py" --length 65536 --cal ruler --four-calls --out "$OUT/ruler64"
rtk proxy "$PY" -B "$PACK/matched_ladder.py" "$RAW_PARENT" "$OUT/matched-seals.json" --workload pg19
~~~

The stand-alone two-phase publisher reads only the first sealed native keys, the stated external queries, the frozen public schedule and the model config. Its read-only archive-hash verification also authenticates the complete source capture outside the measured operator. The issuer's original marks, word calculations and dense error verifier are imported from the finite-dither packet. The four-seal split control only extends the earlier replay's two-offset loop and row-count assertion.
