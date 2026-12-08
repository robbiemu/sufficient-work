# Query anchors on the two development endpoints

The frozen calibration anchor reader reproduces the funded pivot, all adaptive first-entry and heavy decisions, the sampled union and all 512 archived FP32 words per call. At offsets 0 and 383 it reads **18,060,544 and 18,154,624 K bytes** with direct BF16 rows. The same fetched addresses cost **12,203,648 and 12,272,896 B** with signed random reveals. The physical 2+1+1 split reader costs **3,609,984 and 3,418,240 B** on these same calls. Live maxima and masses show what the layouts could buy if the residual were much tighter.

## Inputs and the frozen reader

The two SmolLM3-3B layer-17 group-0 queries have positions 65,088 and 65,471 on PG-19 book 37702. The sealed prefixes contain 65,024 and 65,408 rows. The external bank takes every 48th captured BF16 query from each verified SmolLM3 PG-19 and RULER 16K and 32K layer-17 archive. This is 32 vectors per head and 32,768 B per group. Each head scans its own directory entries and picks the closest vector by Euclidean distance. The absolute anchor and selection rule require only the directory and current query. All results concern these development endpoints.

For each such anchor \(a\), a native seal or eight-row bucket has stored upper endpoints of \(\max_i a^T k_i/\sqrt{128}\) and \(\sum_i \exp(a^T k_i/\sqrt{128})\). Build them from the upper score intervals and convert both upward to FP32. Head and anchor columns start on aligned 128-B lines. The old native geometry holds the decoded center and sixteen outward eight-coordinate residual radii. For residual \(d=q-a\), write the bound on the score perturbation as
\[
D_R = (d^T c_R + \sum_g \|d_g\|_2 R_g)/\sqrt{128}.
\]
The reader bounds this expression outward. It adds \(D_R\) to the stored maximum and multiplies the stored sum by an upper \(\exp(D_R)\). The cap used by the first-entry replay is the smaller of the anchor maximum bound and the old unanchored cap. Fine geometry and anchor columns are fetched only when the chronological walk reaches a block. It buys exact suffix and pivot rows, deduplicates those keys against future proposals and uses the existing seed-0 tape and statistical stop rule.

| Query cost or count | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Directory scan, B | 32,768 | 32,768 |
| Selected head and anchor records, B | 276,480 | 278,016 |
| Existing geometry and membership lines, B | 1,105,408 | 1,111,936 |
| Distinct pivot rows | 58,248 | 60,040 |
| Proposed sealed rows | 64,958 | 65,295 |
| Total direct K B | 18,060,544 | 18,154,624 |
| Total K B at signed random-reveal addresses | 12,203,648 | 12,272,896 |
| Physical signed selective K B | 4,611,840 | 4,534,272 |
| Physical split-prefix K B | 3,609,984 | 3,418,240 |
| Common sampled and suffix V B | 148,224 | 97,536 |
| Common value-norm read, B | 128 | 128 |

The funded pivot winners are [0, 0, 0, 0] and [0, 0, 65457, 0]. Both have zero tie rereads. The actual replay matches the independent terminal address formula already used for the live-max slack screen. The reader records CPU scratch and clock-state counts. The byte totals price persistent reads with in-call retention.

## Grants and causal checks

The exact one-sided residual controls separately take the upper support of the anchor and the true live residual in each region. The control uses the completed tape and matched terminal levels and charges the funded pivot's keys and all geometry lines. Anchor directory and column acquisition are free in this table. Direct and signed-address entries share row addresses.

| Regional cap control | Direct B at offset 0 | Signed B at offset 0 | Direct B at offset 383 | Signed B at offset 383 |
| --- | ---: | ---: | ---: | ---: |
| Exact live region maxima | 978,176 | 2,600,320 | 474,240 | 1,271,808 |
| Frozen 32 nearest, exact residual | 2,222,592 | 4,281,600 | 1,852,288 | 3,648,000 |
| Frozen 32 projected, exact residual | 1,346,304 | 3,160,064 | 800,128 | 1,953,792 |
| Full external projected, exact residual | 1,341,440 | 3,135,872 | 815,488 | 1,892,736 |

The projected variant chooses by minimum Euclidean residual after allowing positive anchor rescaling. The full 1,536-vector-per-head directory costs another 1,572,864 B in direct BF16, already taking both signed-address entries over the corresponding split price before any anchor record is read. The fixed bank's projected control leaves room with exact residuals. Sound regional maxima with a single dyadically rescaled anchor, even granting the additional global row-centered radius in a native record, cost at least 18,001,152 and 18,065,536 direct B in the terminal model with directory and selected records. The corresponding signed-address totals are 12,195,328 and 12,259,328 B.

On the final endpoint, the nearest 32 strictly prior query vectors provide closer anchors. Relative Euclidean residuals are 0.137, 0.387, 0.216 and 0.279. With free exact *prior* regional max and sum entries, the ordinary native geometry's final terminal bill is 12,641,152 B direct. Granting an additional 4-B global radius using each existing record's padding reduces this to 11,213,696 B direct or 9,670,528 B signed addresses, including the funded pivot's 2,136 rows. A separate fit selects and combines two signed previous directions per head with dyadically representable coefficients. Its residuals fall to 0.129, 0.335, 0.161 and 0.246, and its favorable terminal bill is 9,241,472 B direct or 8,876,032 B signed addresses. The four-direction variant loses as well. The causal comparisons grant the previous query's exact anchor endpoints throughout the tested partition, including any rows sealed after its query but known before the final call. Neither growing bank publication nor scores on the existing prefix have been bought in these controls.

## Matched ordinary mass

Retain the dense-truth 16-row region ordering from the approximate screen. The split budget permits 845 and 798 retained regions under that screen's 32-B four-head mass table and exact suffix. The tests sum each region's two bucket uppers on the same retained mask before taking the ratio of total upper unopened weight to total true unopened weight. Here the ordering is a grant and the ratios use a nominal dense verifier.

| Anchor and residual | Offset 0, four heads | Offset 383, four heads |
| --- | --- | --- |
| Frozen 32 nearest, exact residual | 7.88, 22.24, 15.75, 10.55 | 38.03, 25.67, 19.91, 42.57 |
| Frozen 32 projected, exact residual | 3.76, 4.26, 3.54, 4.00 | 7.10, 4.98, 4.20, 4.14 |
| Full external projected, exact residual | 3.53, 4.27, 3.67, 3.99 | 6.23, 5.02, 4.33, 4.64 |
| Prior 32 unscaled, exact residual | | 1.41, 4.62, 1.72, 2.14 |
| Prior 32 projected, exact residual | | 1.40, 3.26, 1.77, 1.99 |
| Prior 32 unscaled, block and global radius | | 30.00, 48,105.21, 286.87, 1,026.12 |

Relative to the development slack targets around ×2 and ×4, only the final projected causal anchor grant fits all four heads. The paid geometry already fails before charging historical anchor construction. Separate extrema contribute looseness even with an exact residual. For anchor scores \((1,-1)\) and residual scores \((-1,1)\), both live scores equal zero. The sum of the separate maxima is two and the anchor sum times the largest residual factor overstates ordinary mass by \((e^2+1)/2\), about 4.19. A zero residual gives exact anchor maxima and mass up to the endpoints' rounding.

## Publication and scope

All 128 fixed anchor columns require 8,847,360 cold-resident bytes and 8,896,512 bytes at the final seal, plus the 32,768-B directory and existing geometry. This is the full bank size inferred from the specified layout. The replay constructs the selected column records to verify the query walk. Each new seal publishes 17,408 logical bytes in anchor endpoints or 32,768 transferred bytes when both streams buy whole lines. Rewriting the existing partial coarse lines adds 16,384 B of reads per seal if the writer cannot retain them. For each arriving key the fixed bank requires 128 width-128 dots and outward exponentiation and accumulation. Standalone cold construction rereads 16,646,144 raw K bytes and each following seal can reread 32,768 K bytes. Fusing publishes from arriving words. Prior-query anchor backfill of an already sealed prefix requires those score operands or a paid substitute. The residuals fail even when that work is free.

These two-call checks recover the existing exact-sample output words. They measure no device time, holdout or p95 and supply no K3 settlement. The near-causal control suggests checking whether a residual cap can retain some exact per-row associations while avoiding a second prefix read.

## Reproduce

Run from the research worktree at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`, with the current native-buckets, split-prefix and directed-sampled-output evidence. Use the verified raw SmolLM3 directory including the four calibration captures. Set PYTHON to the pinned assertion-enabled Python 3.12.10 with NumPy 2.5.5, PACKET to this directory, RAW_SMOLLM3 to the verified raw SmolLM3 directory, and OUT to a writable scratch directory. Set K_BOUND_PACKET to the sibling [exact slack packet](../exact/README.md) as shown below.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export K_BOUND_PACKET="$PACKET/../exact"
rtk proxy "$PYTHON" -B "$PACKET/screen.py" "$RAW_SMOLLM3" "$OUT/screen.json"
rtk proxy "$PYTHON" -B "$PACKET/paid_anchor.py" "$RAW_SMOLLM3" "$OUT/paid_anchor.json"
rtk proxy "$PYTHON" -B "$PACKET/ordinary_and_blend.py" "$RAW_SMOLLM3" "$OUT/ordinary_and_blend.json"
rtk proxy "$PYTHON" -B "$PACKET/verify.py" "$OUT"
~~~
