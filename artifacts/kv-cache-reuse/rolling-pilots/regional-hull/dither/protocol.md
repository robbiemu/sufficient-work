# Independent rounding bounds the total weight of a fixed complement

On the two frozen SmolLM3 PG-19 64K layer-17 group-0 calls, 20-byte dithered key codes certify the ordinary weight of a complement containing thousands of rows above the old high-list threshold. All four heads issue FP32 vectors on both calls. The four original-clock missed-count caps and missed-HT caps cover the independently enumerated decisions at each stop. The cold/seal scanner reads 59,024 packed code records per call. This establishes a linear-size priced statistic for these endpoints. Query-side sublinear discovery, deployment timing, and panel p95 remain open.

| Paid operand or result | Cold | Seal |
| --- | ---: | ---: |
| Original K, including exact tail | 1,552,640 B | 1,650,688 B |
| 59,024 packed residual codes, padded | 1,180,544 B | 1,180,544 B |
| Projected rails / bank / retained addresses | 260,096 / 33,408 / 12,032 B | 260,096 / 33,408 / 12,032 B |
| Run descriptors | 128 B | 512 B |
| Total query K | 3,038,848 B | 3,137,280 B |
| Sampled and exact-tail V | 497,920 B | 117,760 B |
| Split query K / V | 3,609,984 / 148,224 B | 3,418,240 / 97,536 B |
| Available K+V margin | 221,440 B | 260,736 B |
| Stops, original four heads | 54, 45, 32, 44 | 33, 41, 33, 47 |
| Largest observed FP32 error in original weighted RMS | 0.375593% | 0.574526% |

Both sides also buy a 128-byte maximum V-norm line. The reader amortizes repeated accesses to bought keys and values within a call. Independent reconstruction uses original BF16 operands to upper-bound the error of each actual FP32 vector. Each head is a separate fixed-policy coverage statement.

## Weighted log-error certificate

Fix original keys, values, a query, a preselected subset, and a shift obtained from the paid rows. On the remaining rows O write s_i for the exact shifted logit and D = Σ exp(s_i). The quantizer yields observable upper logits x_i with x_i ≥ s_i + ε_i. The variables ε_i are centered and independent across rows, with E exp(t ε_i) ≤ exp(t² v_i / 2) for every real t. The variance proxies v_i come from published deterministic ranges and the current query. For δ in (0,1) put z = √(2 log(1/δ)) and a_i = exp(x_i). Then except with probability δ,

    D ≤ Σ a_i + z √(Σ v_i a_i²) + max_i a_i (exp(z√v_i) − 1 − z√v_i).

To prove it, let λ_i = exp(s_i)/D. These are fixed by the original data. Chernoff's inequality bounds Σ λ_i (s_i−x_i) by z ‖√v λ‖₂. On this event set r_i = z √v_i λ_i / ‖√v λ‖₂, taking the zero vector if the denominator vanishes. Jensen then yields

    Σ exp(x_i + √v_i r_i) = D Σ λ_i exp(x_i − s_i + √v_i r_i) ≥ D.

For 0 ≤ r ≤ z, the exponential series gives exp(c r) ≤ 1 + c r + (exp(cz)−1−cz) r²/z² for c ≥ 0. Cauchy bounds the sum of the linear terms, and ‖r‖₂² ≤ z² bounds the sum of the quadratic terms by one maximum. This argument needs concentration of a single fixed scalar projection. It makes no claim that the norm of the actual row-error vector lies in that ball.

A second event with risk δ bounds the largest individual omitted weight by max_i exp(x_i+z√v_i). Apply the one-row lower-tail inequality to the fixed true maximizer. Its identity need not be known to the reader. In the paid replay δ=1/800 for each event. The ordinary mass below one proves the paid pivot is the global pivot. Separate retained-word risk 1/25 and full-grid missed HT/count risk 3/400 bring the combined total to 1/20 per head and fixed policy. A deterministic preselection and the purchased code operands precede the independent original Li marks. A fixed ideal-random theorem applies to an exogenous captured query; a seed reused with feedback-dependent future queries needs further justification. Philox plus integer words describes the reproducible finite test.

For one omitted row all three terms add to a exp(z√v). For N equal a_i and v_i=v, the second and third terms relative to Σa_i scale as z√(v/N) and (exp(z√v)−1−z√v)/N. Selecting only rows with negative observed code error violates the fixed-mask hypothesis. For example take 200 unit weights with independent equiprobable ±1 log errors. Conditional on 100 negative errors, choosing those 100 as the complement makes the formula with δ=1/800 smaller than 66, although their mass is 100. With more rows this selection fails with probability tending to one. Buying additional exact rows after certification can safely subtract their lower weight from a bound on the original fixed complement.

## Published operands and append cost

Five external query histories give the existing phase-trained 128-dimensional integer basis, fitted at the known positions 65,088 and 65,471. RULER 64K key widths and external projected query second moments fix a 160-bit allocation with at least one bit per axis. A separate RULER mean four-head query is rotated to each scheduled position. Each phase ranks new rows by the largest anchor score relative to row zero, giving head zero twice the priority of the other heads in the weight domain. This deterministic proposal is available before any random rounding. The cold run retains 6,000 rows per phase. Each subsequent 128-row run supplies twelve choices for use once it ages. Readers buy all rows of the three newest incremental runs directly. The cold prefill is a single immutable run; at the final seal this rule adds 384 paid rows. Neither endpoint uses the other's future query words.

Each 128-row page stores a signed int16 min/max rail in each projected coordinate. Scale is 2^-6 and extrema round outward. Take a step Δ on the 2^-16 lattice that covers the span with 2^b−1 intervals. For actual projected coordinate y, set t=(y−L)/Δ, t₀=floor(65536 t)/65536, and draw U uniformly from {0,…,65535}/65536. The b-bit code is floor(t₀+U). Decode as L+Δ(code−U+65535/131072). Its error around L+Δt₀ is uniform on the centered grid and independent across distinct rows and coordinates under the ideal law. A uniform continuous variable on the length-Δ centered interval contracts to the discrete grid midpoints by conditional expectation. Its moment generating function is bounded by exp(t²Δ²/24), as follows from sinh(x)/x ≤ exp(x²/6) by the power series. Thus for projected query coefficient vector b the variance proxy for the scaled logit is Σ b_j² Δ_j²/(12×128). Constant coordinates decode exactly. An absolute bin correction for t−t₀, a signed bound for the exact dyadic query reconstruction remainder on native raw rails and outward score/exponential/sum bounds supply x_i. The packed bit stream, descriptor, raw IDs, basis and native rails feed the reader through byte buffers.

The writer stores one packed complement stream and retained ID list per phase, sharing the basis and page rails. The corrected cold metadata ledger totals 2,687,104 B, including the two phase templates and the persisted row-zero anchor line. Each 128-row append writes 6,272 B of charged metadata, reads the preceding 512-B native rail and 128-B row-zero anchor line and contributes 32,768 B of native raw backing. Cold raw backing occupies 16,646,144 B. A standalone cold rank-then-encode writer reads two 16,646,144-B raw K passes; a 128-row seal fits one raw K buffer. Each row requires 1,024 anchor products, 16,384 basis products and 128 finite random words, plus bit packing and rank selection. The separate common norm publication reads or consumes each raw V once, adds a 128-B record per snapshot and reads a preceding 128-B norm on appends. External calibration and the two phase schedules are fixed setup, and training is outside the query comparison. These bytes are charged separately from the paired query margin.

## Boundaries and validation

Cold residual mass caps are 0.047293, 0.018438, 0.013670 and 0.027118 in pivot units. The final-seal caps are 0.018446, 0.030202, 0.003605 and 0.009918. Among the unopened rows respectively 1,742/384/375/727 and 315/807/42/186 exceed 2^-18 by head. The original sample marks produce 377/21/3/26 missed rows cold and 3/20/1/21 at the final seal. The largest per-head missed HT fraction upper is 3.67% and 4.59%. The separate maximum guarantee proves no original heavy omission for head 2 on either call. The exact observer sees zero omitted heavy rows on all eight heads. Common multiplicative inflation of the final scalar caps preserves at least the witnessed allowances at these stops through 0.522% cold and 3.591% at seal. Larger inflation can change stopping and V reads.

Turning off the three recent exact runs lets the append stream's twelve retained rows per seal omit recent spikes. The resulting head-zero ordinary upper is 3.09788 at the final call. The reader buys dense K and V, totaling 18,256,640 B of K including the attempted index, 16,760,832 B of V and the common norm. Doubling all cold mass bounds also exhausts the word grid. Its dense fallback pays 18,148,992 B of K, 16,662,784 B of V and the common norm. Both dense completions retain previously read raw operands and certify the actual dense FP32 replacement.

A sublinear producer might bound the three computable quantities Σ a_i, Σ v_i a_i² and max_i a_i(exp(z√v_i)−1−z√v_i) over a larger indexed region. The same theorem accepts any simultaneous deterministic uppers. A finite dictionary of independently and unbiasedly rounded keys could sum repeated decoded codewords from an append-maintained histogram. The measured scanner here decodes the entire fixed complement and pays its value rechecks; it supplies no such sparse aggregate.

## Reproduction

Use the [checked reader, commands and ledgers](README.md) for all paid and boundary replays.
