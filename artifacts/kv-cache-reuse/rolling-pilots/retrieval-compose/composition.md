# Composing retrieval with directed rolling value certificates

Baseline `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`; the fixed-address experiment uses files committed at that revision. The accompanying review checks the real-arithmetic claims and the fixed-address CPU diagnostic. Formalization, native emitted-word replay and latency are follow-up work.

## Deterministic ordinary retention

For each head let T contain the exact suffix and retained rows, S and E its exact ordinary weight and weighted original squared-norm totals, and O the omitted weight. Write P=S/(S+O), y_T=N_T/S, M_T²=E/S, M²=Q/Z and y=N/Z. The index supplies an upward d≥O/S, for example from disjoint regional mass uppers divided by a retained mass lower, using a single head-specific shift. Regional and retained endpoints must refer to the same weight units. No omitted original values are needed.

Suppose the retained checker for the ACTUAL words x gives u≥‖N_T−Sx‖/√(SE). Set μ=1−P and use M_O for omitted conditional RMS when μ>0. Splitting y=P y_T+μ y_O gives ‖x−y‖≤(u+μ)M_T+μ M_O. Cauchy with M²=P M_T²+μ M_O² therefore gives

    U² = u² + (1+u)² d.

The best possible implication of these two numerical inputs is sharp in the black-box contract. Take all retained values equal to 1, x=1+u and every omitted value equal to −P/(u+μ), for positive μ. At u=.049 and τ=.05, d≤99/1100401 or μ≤99/1100500 suffices. An exact 5% retrieval output bound by itself does not reserve any positive coding budget.

Two refinements use actual observable sizes. Let B_T be the outward retained numerator residual bound and b≥‖x‖√(S/E). Retained-directed totals give u=B_T/√(S⁻E⁻) and b=‖x‖⁺√(S⁺/E⁻) when the lower totals are positive. For true r=O/S, bound residual magnitude by B_T+O‖x‖+√(OQ_O), with Q_O the omitted weighted energy. Cauchy in the two-component vector (√E,√Q_O) proves

    U² ≤ [(u+r b)²+r]/(1+r).

For u≤1 the right side is increasing in r because its derivative has numerator b²r²+2b²r+2ub+1−u². Substitute d. Alternatively, a paid upper norm V_j for original values and paid mass cap O_j⁺ on each disjoint unopened region j give the direct upper

    [B_T+Σ O_j⁺(V_j+‖x‖⁺)] / √(S⁻E⁻).

Take the smallest valid upper. True lower additional mass/energy may increase the latter denominator. Never insert an upper bound into the denominator as a lower bound. With a verified zero retained signal, x=0 obeys ‖x−y‖≤√μ M directly. A zero lower energy can also arise by truncation, and by itself proves no zero-signal fact.

A reader may propose a deliberately shrunken output. Choose a computed 0<s≤P, e.g. a downward 1/(1+d), and certify ‖sN_T−Sx‖≤s u√(SE) for its emitted words. In the full law, split the retained distribution into pieces with masses s and P−s. Triangle and Cauchy give

    ‖x−y‖ ≤ s u M_T + (P−s) M_T + (1−P) M_O
            ≤ √(s u²+1−s) M.

The first step also covers P=1 directly. This avoids a presumed exact FP32/BF16 multiplication by s, because the checker uses x itself. At known P=s the inequality is sharp with aligned errors. The allowable certified 1−s for u=.049 is 99/997599, about 0.009924%. This equals the actual missing mass when s=P.

In the published rank-one signed-beacon example of `artifacts/kv-lazy-tree/head-specific/ordinary.md`, every n≥512 and every matching signed query satisfy n/W≤1/131072. Keeping its six most recent matching beacons leaves ≤1/131072+8⁻⁶/(1−1/8)=11/917504. At κ=4 the index therefore certifies μ≤11/229376 within six leaves per head. For opposing heads the group opens at most twelve B-row leaves, plus the fixed window/boundary. A conditional emitted receipt u≤.0494 implies full U≤.049931692 with the unchanged-output bound. The exact-arithmetic reader meets the .049 coding allowance with its ideal caps. Actual numerical success is subject to the original retained reader's directed gate or recovery.

## Exact sampled candidates

Freeze the cache, query and level θ. Let a_i=w_i for the exact window and heavies, a_i=θ for true light hits and a_i=0 otherwise. Write A=Σa_i, N_a=Σa_iv_i. Let c be a deterministic fixed point for this input and level. Zero and an exact-window-only center suffice. Condition on the fixed current input, including deterministic head shifts, grid and centers. Row marks are iid uniforms and independent of that input. Heads and levels can share the same mark for a row, but each head uses its own membership, heavy status and coefficient. The centered Bennett event for original values is ‖Σ(a_i−w_i)(v_i−c)‖≤b. The companion count and energy events supply D∈[d⁻,d⁺], Q≥q⁻ for the full ordinary population. Compute an outward R_x≥‖N_a−A x‖ on the selected words x via masked rolling and A∈[A⁻,A⁺]. Then

    N−Dx = (N_a−A x) − Σ(a_i−w_i)(v_i−c) + (A−D)(x−c).

For both d in {d⁻,d⁺} require

    R_x+b+max(|A⁻−d|,|A⁺−d|) ‖x−c‖⁺ ≤ τ√(d q⁻).

The difference between the right and left sides is concave in d, hence both endpoints cover the interval. This proof holds for sample-adapted coded tile modes and for actual FP32/BF16 words. The underlying concentration always concerns the fixed original v_i. Applying it directly to sample-adapted reconstructions changes its probabilistic hypotheses. When the centered range is exactly zero, use b=0 and retain count, mass and actual-word tests. The heavy and window mean can be nonzero under a separately chosen center. Sample-weighted energy cannot be treated as dense energy. A window row (w=1,v=0) and light row (w=1/100,v=100,θ=1) give sample energy 10000 on a hit whereas original Q=100, and zero sample energy on a miss.

Paid statistics can enclose the existing Bennett count and variance procedure in `artifacts/kv-bridge/proof.md`. Obtain exact sample memberships (or certified comparisons), heavy weight endpoints, the append-maintained original norm bound V, and lower original row energies from selected certificates. Lower C_− using the lower energies and an outward inversion. For the observable centered variance proxy, bound each ‖v_i−c‖ by V+‖c‖ or by ‖t_i−c‖ plus a row error bound. A full row has its published r_i. A coarse corrected row can use γ+σ√(1−1/B), because the transpose of the centered residual matrix C sends the all-ones vector to zero and ‖Cᵀ(e_i−1/B)‖≤σ√(1−1/B) with 1 the all-ones vector. Compute the observed upper argument with lower first-entry weights and outward arithmetic. Directed exponent, confidence inversions/Bennett radius, dot products, unit conversions and cuts are all part of a finite-word guarantee. If the supplied level quality bound already spends 5%, obtaining a smaller stochastic radius or a further paid sample can be necessary.

Use predetermined failure budgets for all tested levels and allocate across heads if claiming a simultaneous group guarantee. Shared marks and revisited levels do not give independent failure events. A valid emitted-or-unavailable algorithm bounds P(issuing an invalid vector), without claiming conditional-on-issuance coverage. Deterministically certified dense recovery adds no probability allocation. A fresh randomized retry requires its own allocation or confidence sequence.

## The rolling adapter and paid traffic

Embed each head's true retained weights or ideal a_i into the original B-coordinate tile with exact zero BOTH endpoints on rows outside its support. Apply the original full-width spectral spread and unchanged writer receipt. An all-zero head has exact tile contribution zero. Empty-for-all tiles need no value scan. A two-row tile of centered residuals (1,−1), γ=0, σ=√2 gives residual 1 for weights (1,0). A spread restricted to the retained member would give zero, whereas full-width b=1/2 gives exactly one.

For selected values t_i compute the directed cap using A_code for original−selected numerator, W for weight-interval gaps, J for accumulation, H=‖N̂−Â x‖ for actual words, and D_num‖x‖ for denominator rounding. Their sum is R_x. Use appropriate retained weights or HT a_i throughout. Keep per-head masses positive or take an independently proved zero branch. Publish/charge masked scratch, observed endpoints and retained/reconstructed records needed after key discovery. At a wider ordinary cutoff or new HT level the support and coefficients may change on prior tiles. Store and charge enough scratch to replace earlier contributions or read those records again. Do not add two full-tile budgets for overlapping masks. After a failed gate it is valid to refine the current value codes, open more keys, or run the original dense-key/complete recovery charging any rereads. If physical or arithmetic recovery fails, emit `Unavailable`.

The fixture `check_composition.py` exercises the physical 4.9% writer's codec and emitted FP32/BF16 cast with exact rational ledgers. A retained-only output and a 5%-accurate retrieval output separately pass while the combined actual words exceed 5%. Because the input is constant on each seal, the script builds one representative positive physical tile and reduces the equal-weight repetitions algebraically.

`price_frozen_mask.py` verifies both archived selection hashes and common raw data identity, then joins the committed sample-address masks to the compressed V prefix sizes and cold 128-byte line incidences. At offsets 0/383 the existing HT sample unions hit 142/58 tiles. Zero-refinement V floors including the exact suffix, requested 784-byte certificates and addressed two-entry directories are 1,243,008/518,400 B against the sampled BF16 comparator's 148,224/97,536 B. Even supplying all certificates/directories free, fund at least the full V prefixes at 1,103,616/449,792 B against raw pooled values of 131,584/81,152 B. A hypothetical row-or-tile oracle reusing all compulsory lines can save at most 22,016/22,528 B in V when certificate/refinement/extra backing are granted. These counts hold only on the archived final sample unions and selected 128-row wire format. Adaptive decisions, retry, construction/storage, and device traffic remain separate.

The next experiment can freeze either a fixed nonadaptive level or an adaptive gate recomputed on paid data. Price the same signed key discovery and original numerical/failure target across arms. Use exact BF16 gathers for sparse tiles, or price an explicitly maintained row-addressable coded layout. For a raw/coded hybrid charge its additional backing and appends. Capture every per-level access and scratch/spill or restrict the implementation to stated bounded retention. Score a full group only when every head's final bound passes. Record reached keys, value modes, actual words, precision/retries and line totals, then use dense originals only for independent verification.
