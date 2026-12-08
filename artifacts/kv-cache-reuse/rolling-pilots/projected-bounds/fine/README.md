# Joint native key support on the 64K PG-19 development calls

The directed eight-row key code stage reproduced the original adaptive first entries, heavy rows, shared V addresses and all 1,024 FP32 words. The addressed reader paid **1,829,376 and 866,304 B** in query key traffic after receiving exact live maxima for regions of 16 or more rows. Manufacturing those parent grants required **16,646,144 and 16,744,448 B** of sealed-key reads. The packet establishes a paid fine stage and measures what a parent implementation would have to buy. [Directed replay](directed_fine.py) · [Receipt](directed-fine.json)

| Query bytes and decisions | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Parent grant lines | 149,120 | 94,592 |
| Fixed codebook | 8,192 | 8,192 |
| Fine records touched | 1,448 | 648 |
| Fine record reads | 1,112,064 | 497,664 |
| Raw BF16 key reads with exact suffix | 559,872 | 265,728 |
| Directory | 128 | 128 |
| Total query key bytes with parent grant | 1,829,376 | 866,304 |
| Physical split comparator | 3,609,984 | 3,418,240 |
| Raw split headroom after lookup | 1,780,608 | 2,551,936 |
| Sampled and suffix value reads | 148,224 | 97,536 |
| Common value-norm bytes | 128 | 128 |
| Earned levels | 39 / 39 / 31 / 38 | 32 / 36 / 32 / 43 |
| Pivot rows | 0 / 0 / 0 / 0 | 0 / 0 / 65,457 / 0 |

## Fine record and walk

The writer learns 32 scalar codepoints per native key coordinate from the first 65,024 sealed group-0 rows, stores the codebook as binary16, and freezes it across the next three 128-row seals. Each row uses 80 B of packed five-bit indices and eight two-byte upward residual norms over consecutive 16-coordinate groups. Eight such rows occupy six aligned 128 B lines. For stored codepoint vector \(c_i\), residual group radii \(R_{ig}\), and native query \(q\), the fine ceiling is the outward evaluation of

\[
\max_i\left(\frac{q^T c_i+\sum_g \|q_g\|_2 R_{ig}}{\sqrt{128}}\right).
\]

The writer encloses each residual around the exact decoded codepoint vector. The reader bounds the center score, query group norms, nonnegative product sum and scale outward using the existing certificate intervals. The sample walk inherits the minimum of its ancestor and leaf ceilings. The pivot and surviving proposals buy raw BF16 scores. Codebook and leaf lines are read when first reached and retained for the call. The dense verifier runs after each issue and verifies each touched fine cap and every adaptive sample and heavy decision on the original shared tape. The largest outward normalized RMS ratio in the replay was 4.8771% cold and 4.8756% at the final seal under the original ideal-mark confidence assumptions. [Replay and validation](directed_fine.py) · [Receipt](directed-fine.json)

For a two-coordinate illustration, take keys \((1,-1)\) and \((-1,1)\) and query \((1,1)\). Both row scores are zero. The sum of the two independently attained coordinate maxima is two before scale. Exact codepoint rows and zero radii preserve the two cancellations. For nonzero residuals, the group norm still pays for all feasible residual directions. Combining the projected maximum of one row with the residual maximum of another can consume much of the available slack.

Initial publication writes 6,242,304 B of records and the 8,192 B codebook. A separate cold fit and encode pass each reads 16,646,144 B of raw K input. Each later 128-row seal writes 12,288 B and a standalone encoder reads 32,768 B of arriving keys. These standalone fine index input passes can use arriving operands once the codebook is frozen. Fine resident bytes including the book are 6,250,496 cold and 6,287,360 at offset 383. Direct raw backing and the 260,096 / 261,504 B parent-grant writes are separate. The reader's query bill charges exact support lookups and terminates with the original certificate. Parent manufacture remains a full scan. Device time, transfer overlap and peak scratch were outside this replay. [Publication ledger](directed-fine.json)

## Geometry and parent screens

These nominal screens use the authenticated BF16 rows, the original completed marks and already-earned terminal levels. Most give away exact center, pivots, projected supports, covariance contractions or ancestors to isolate one source of looseness. Their numbers are design diagnostics. The directed fine replay above independently bounds the real transferred leaf centers and radii.

| Screen | Cold finding | Final-seal finding |
| --- | --- | --- |
| External native rank-31 K PCA | 69.7% calibration K variance, 2.58–3.11 logit dot RMSE | 2.80–3.22 logit dot RMSE |
| External score-aware rank-31 without phase alignment | 98.5% calibration variance in the score metric, 5.09–6.59 logit dot RMSE | 6.67–8.09 logit dot RMSE |
| Exact score covariance bound over 16 rows | 4,766,720 B raw-only | 2,403,072 B raw-only |
| Two locally PCA-split eight-row covariance ceilings | 1,337,344 B raw-only | 591,872 B raw-only |
| Exactly aligned frozen rank-31 Q, actual pointwise score error | 0.81–1.02 logit dot RMSE | 0.70–1.04 logit dot RMSE |
| Fixed 512-position rank-64 Q band, exact projected maxima plus local residual balls of eight | 2,929,152 B raw-only | 1,092,608 B raw-only |
| Dephased cold K rank 64, exact projected row scores and row-specific residual norm bounds | 887,040 B raw-only | 652,800 B raw-only |
| Dephased rank-64 grouped quantized shape with every base record read | 4,163,584 B | 3,803,392 B |
| Same grouped codes and 32-row true ancestor plus two logits granted | 2,470,400 B for base and raw | 1,640,448 B for base and raw |

Frozen external calibration uses 96,256 native keys and 6,144 query vectors from independent PG-19 and RULER 16K and 32K histories. The calibrated score metric is the uncentered query second moment. Standard K PCA uses centered K. The in-history development fits use sealed keys available at the cold boundary. The exact 16-row covariance diagnostic uses the mean and exact contraction of the centered scatter, with the centered Cauchy coefficient \(\sqrt{(m-1)/m}\) for \(m\) rows. The epoch screen separates locally projected exact support from residual support; exact residual contraction can be favorable while the corresponding whitened spherical residual bound loses even with exact projected maxima and centers granted. [Rank screens](rank.json) · [Epoch and split screens](local.json)

Exact positional phase alignment in the query diagnostic rotates independent calibration queries to the position of each call. The pinned checkpoint applies rotary at layer 17 with theta 5,000,000. At rank 31 phase alignment reduces the observed relative query residual from 75.2–88.1% to 17.5–28.5% across both endpoints. The shared prospective lattice takes 64 samples at stride eight in the fixed planning window [65,088, 65,600), and stores one 128 by 64 int16 frame at step \(2^{-14}\). The band diagnostic grants the orthonormal frame and exactly projected local means and extrema. Its report covers the two endpoint calls. The exported lattice uses a dyadic approximation and a paid implementation would need to account for its Gram matrix. [Phase-alignment fitting](rotary_screen.py) · [Phase-band fitting](phase_band.py) · [Band results](band-v2.json)

The dephased K diagnostic instead transports both the stored key and the live query into the frame of each key position. The fit uses K only. Cold rank 48 captures 88.98% of dephased K variance and yields 0.48–0.59 logit RMSE across the two endpoints. The physical-size dephased screen models a 16-row rank-64 record with 30 B of projection code per row, eight four-bit group radii per row and a shared 34 B residual center record. Its aligned footprint is 640 B. The shape uses nominal rotary and basis arithmetic, with modeled upward quantization of grouped radii. A directed transfer format would need to account for the rotation, frame inverse, and codebook lines. [Key dephasing](phase-key.json) · [Grouped code screen](dephased-grouped.json)

The hybrid export gives page maxima, covariance controls and the prospective-band support shapes for 8, 16, 32, 64 and 128 rows. A low mark \(u\le t\) can route immediately to a raw read. For a higher mark, a region is cold for every head when its score ceiling is below each \(p_h+\log(t\tau_h)\). At \(t=1/16\), the band rank-64 32-row grant leaves 1,221 of 2,032 cold and 678 of 2,044 final-seal blocks active by this cutoff. True 32-row maxima plus two logits leave 848 and 417 active. The exact dephased pair support control roughly matches the full box at this size. Grouping 32 canonical PCA axes in each component and granting exact live component maxima leaves 794 and 374 blocks active. Those component maxima also need acquisition. [Hybrid arrays and counts](hybrid-caps.json) · [Canonical pair/component control](coarse-pairs.json)

## Reproduction

Use the research worktree at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the audited bound-slack, native-buckets, projection, progressive-prefix and directed-sampled-output packets. The scripts use assertion-enabled Python 3.12.10 with NumPy 2.5.5. From that checkout root, set `REPO` to `$PWD`, `RAW` to the verified `raw/smollm3` directory, `CONFIG` to the pinned local SmolLM3 `config.json`, `PACKET` to this folder, `PYTHON` to the pinned interpreter, and `OUT` to an empty writable output directory. The source pins listed in each receipt and the two checksum manifests fix the inputs to this packet.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy shasum -a 256 -c "$PACKET/REPLAY-DEPENDENCIES.sha256"
rtk proxy "$PYTHON" -B "$PACKET/directed_fine.py" "$REPO" "$RAW" "$OUT/directed-fine.json"
rtk proxy cmp "$OUT/directed-fine.json" "$PACKET/directed-fine.json"
rtk proxy "$PYTHON" -B "$PACKET/rank_screen.py" "$REPO" "$RAW" "$OUT/rank.json"
rtk proxy "$PYTHON" -B "$PACKET/local_screen.py" "$REPO" "$RAW" "$OUT/local.json"
rtk proxy "$PYTHON" -B "$PACKET/joint_quant.py" "$REPO" "$RAW" "$OUT/quant.json"
rtk proxy "$PYTHON" -B "$PACKET/progressive_joint.py" "$REPO" "$RAW" "$OUT/progressive.json"
rtk proxy "$PYTHON" -B "$PACKET/rotary_screen.py" "$REPO" "$RAW" "$CONFIG" "$OUT/rotary.json"
rtk proxy "$PYTHON" -B "$PACKET/phase_band.py" "$REPO" "$RAW" "$CONFIG" "$OUT/band-v2.json" "$OUT/phase-band.i16"
rtk proxy cmp "$OUT/phase-band.i16" "$PACKET/phase-band.i16"
rtk proxy "$PYTHON" -B "$PACKET/hybrid_caps.py" "$REPO" "$RAW" "$OUT/phase-band.i16" "$OUT/hybrid-caps.npz" "$OUT/hybrid-caps.json"
rtk proxy "$PYTHON" -B "$PACKET/phase_key_geometry.py" "$REPO" "$RAW" "$CONFIG" "$OUT/phase-key.json"
rtk proxy "$PYTHON" -B "$PACKET/dephased_codes.py" "$REPO" "$RAW" "$CONFIG" "$OUT/dephased-codes.json" "$OUT/dephased-codes.npz"
rtk proxy "$PYTHON" -B "$PACKET/dephased_grouped.py" "$REPO" "$RAW" "$CONFIG" "$OUT/dephased-grouped.json" "$OUT/dephased-grouped.npz"
rtk proxy "$PYTHON" -B "$PACKET/coarse_pairs.py" "$REPO" "$RAW" "$CONFIG" "$OUT/coarse-pairs.json"
~~~

`hybrid-caps.npz` supplies `pivot_<offset>`, `tau_<offset>`, `marks_<offset>`, `score_<offset>` and `<arm>_<offset>_<rows>` arrays. Parent arms are `exact`, `exact_plus1`, `exact_plus2`, `covariance`, `band48` and `band64`. The two dephased `.npz` files supply `dephased<rank>_<offset>_<rows>` and `grouped<rank>_<offset>_<rows>` with `_rows` for individual row caps, which preserve each row's codepoint, radii and positional phase. The archive case is SmolLM3 PG-19 book 37702, layer 17, group 0, with native query positions 65,088 and 65,471. This is a two-call design cohort with a known prospective phase schedule. Transfer to other histories, layers, or later phase windows remains open.
