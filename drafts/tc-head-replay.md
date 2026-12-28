# Strict decisions on the pinned head

The [T2d question](../investigation/fb1b77f6-13da-4d19-9342-60b74adb781a.md) asks what survives a faster product. On a bias-free Qwen head, the [guarded implementation](tc-strict-product.md) agreed on all **19,424** strict comparisons. The packed candidate path made five false acceptances and four false rejections before the guard. [A separate directed-rounding audit](../artifacts/tc-decision-sprint/t-directed.jsonl) decided each of these nine cases and confirmed all nine repairs. The BF16 path incurred enough extra work to lose to the guarded FP64 path on all three inputs. Guarded FP32 took less time than guarded FP64 on all three. An ordinary library FP32 control was faster still and happened to agree on these comparisons.

## Which arithmetic and which threshold?

The score is the single-position dot product of two softmax-head gradients. Accept only when it strictly exceeds the represented cutoff. [Lean](../lean/DecisionCertificates/StrictCutoff/Proof.lean) checks this logic given an enclosure and a correct fallback. The [Lean arithmetic theorem](tc-kernel-proof.md) derives that enclosure from local arithmetic and trace assumptions for these inputs. Matching this model to the [specified C++ loops and binary64 reductions](tc-strict-product.md) remains a written argument. A vendor kernel would require its own argument.

Use the exact binary32 inputs with $C=151936$ BF16-exact weight rows, width 896. The BF16 variant rounds the candidate features to BF16 then performs binary32 multiplication and addition. FP32 keeps the features at their original precision. Both use the guarded FP64 validation computation and reuse those validation results for FP64 repairs. The library controls instead compute **both** products in their selected precision, use the library exponential in binary64, and share the signed nonnegative reductions. The library controls have no guard. The experiments do not isolate every cause of disagreement between unlike libraries.

[Shifted](../artifacts/tc-decision-sprint/t-final-shift.json) uses 248 candidates, queries 0, 1, 2, 3 and cutoff zero. [Public code](../artifacts/tc-decision-sprint/t-final-public_code.json) and [public prose](../artifacts/tc-decision-sprint/t-final-public_prose.json) each use 1,152 candidates, queries 0, 12, 24, 36 and two thresholds. Share a candidate's products across both cuts and all four queries. The second threshold is the archived Q4, offset-zero, .90 word for that query in the [Spark receipt](../artifacts/tc_t_precision_spark.json.gz). No threshold was refit on the test rows.

| Query | Binary32 word as unsigned decimal | Value widened exactly to binary64 |
| ---: | ---: | ---: |
| 0 | 1062732650 | 0.84380209445953369140625 |
| 12 | 1117079574 | 74.6407928466796875 |
| 24 | 1099327842 | 16.801456451416015625 |
| 36 | 1142990400 | 642.59765625 |

The [earlier BF16 audit](../records/ca58c176-f342-4732-878a-7f872358a062.md) motivated the precision controls. The three public code zero-cutoff disagreements coincide by candidate and query with the earlier witnesses. Device arithmetic, captures and tuning thresholds need not coincide across runs. This is a new checked CPU path on pinned Spark inputs, with no claim about the accuracy or speed of an A100 instruction.

## Coverage and paid repairs

A pending pair at either threshold causes a whole candidate reread. For pending pairs and distinct rows, the slash separates zero and nonzero cutoffs. The raw error column counts false acceptances and false rejections across all cutoffs. A dash means the second cut was absent.

| Input | Mode | Raw false accept / reject | Pending pairs by cut | Distinct rows by cut | Shared FP64 rereads |
| --- | --- | --- | --- | --- | ---: |
| Shifted | BF16 | 1 / 0 | 244 / – | 129 / – | 129 |
| Shifted | FP32 | 0 / 0 | 1 / – | 1 / – | 1 |
| Code | BF16 | 1 / 2 | 1,254 / 176 | 729 / 132 | 770 |
| Code | FP32 | 0 / 0 | 5 / 0 | 5 / 0 | 5 |
| Prose | BF16 | 3 / 2 | 1,535 / 818 | 865 / 526 | 984 |
| Prose | FP32 | 0 / 0 | 9 / 6 | 9 / 6 | 15 |

The guarded FP64 reference had no pending flags. No wide trace required a Decimal or rational repair after the FP64 check. Per guarded return, with $N$ candidate rows and $b$ rereads, count $(N+4+b)C$ length-896 head dots plus a norm scan of all weights, the feature products, reductions, guards and data movement. A separate check of all nine disagreements used 80.32 s inside the Decimal audit and two extra head products per disagreement. It did not supply the timed decisions.

For candidate 169 and query 2 in the shifted capture the [recovered CLI audit](../artifacts/tc-decision-sprint/cli-witness.json) placed the exact score between $4.6635\times10^{-12}$ and $4.7272\times10^{-12}$. The guarded FP64 interval fits inside it at $[4.6953554,4.6953565]\times10^{-12}$ after rounding out the displayed digits. Both strictly accept. The CLI interval is byte-identical to the [existing directed result](../artifacts/tc_t2_cutoff_interval.json), so these count as a single piece of evidence. On the same panel candidate 59 and query 2 have a negative score near $-2.702\times10^{-6}$ despite a raw BF16 acceptance. At a nonzero cutoff, prose candidate 177 and query 0 score about 0.84677, strictly above the first word in the table. Prose candidate 728 and query 36 score about 626.27, strictly below 642.59765625. The [directed intervals](../artifacts/tc-decision-sprint/t-directed.jsonl) include the complete decimals.

## Elapsed time

Single numerical thread on Spark CPU. Each row is a median in seconds after one warm-up and three returns in rotated order. Timing starts with resident, validated arrays. Preparation includes a weight norm scan on guarded paths or a conversion on library64. Head includes mass formation. Decision includes feature products, signed sums, classification and guards. Return includes all repairs. The final column adds one measured common input validation charge per call. This checks both candidate and query arrays, checking the shared weight matrix twice. Medians of components need not sum to the median of totals. Compression, file access, hashing, benchmark-only reference generation and correctness checks are separate from the measured calculation.

| Input | Kernel | Prepare | Validation head | Candidate head | Decision | Repair | Return | With input check |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Shifted | Library32 | 0 | 0.056 | 0.810 | 0.114 | 0 | 0.980 | 1.193 |
| Shifted | Library64 | 0.040 | 0.112 | 1.511 | 0.115 | 0 | 1.776 | 1.989 |
| Shifted | BF16 | 0.140 | 0.076 | 2.366 | 0.116 | 2.503 | 5.203 | 5.416 |
| Shifted | FP32 | 0.139 | 0.076 | 2.382 | 0.116 | 0.020 | 2.733 | 2.945 |
| Shifted | FP64 | 0.139 | 0.076 | 4.701 | 0.117 | 0 | 5.032 | 5.245 |
| Code | Library32 | 0 | 0.058 | 3.824 | 0.582 | 0 | 4.462 | 4.726 |
| Code | Library64 | 0.040 | 0.116 | 7.270 | 0.635 | 0 | 8.063 | 8.327 |
| Code | BF16 | 0.350 | 0.131 | 13.062 | 0.738 | 21.375 | 35.418 | 35.682 |
| Code | FP32 | 0.168 | 0.078 | 17.053 | 1.093 | 0.212 | 18.935 | 19.199 |
| Code | FP64 | 0.420 | 0.147 | 26.857 | 0.756 | 0 | 28.032 | 28.296 |
| Prose | Library32 | 0 | 0.057 | 3.788 | 0.562 | 0 | 4.407 | 4.668 |
| Prose | Library64 | 0.039 | 0.113 | 7.027 | 0.565 | 0 | 7.744 | 8.005 |
| Prose | BF16 | 0.177 | 0.076 | 10.176 | 0.565 | 19.203 | 30.192 | 30.453 |
| Prose | FP32 | 0.177 | 0.076 | 10.247 | 0.565 | 0.294 | 11.353 | 11.614 |
| Prose | FP64 | 0.176 | 0.076 | 21.892 | 0.568 | 0 | 22.713 | 22.974 |

The code comparison was particularly variable. The three BF16 times spanned 31.3–40.9 s, and FP32 times 18.0–20.6 s. This is a small live-server experiment. Treat these as observations at the recorded settings.

## Exact equality and invalid reports

The [controls](../artifacts/tc-decision-sprint/t-final-controls.json) use a four-class fixture with candidate perturbations $-2^{-10},0,2^{-10}$ that become indistinguishable after packing one logit input. At the predecessor of $1/4$, exactly $1/4$, and its successor, the three rows return FFF, TFF, TTT. They exercise the rational repair. The 512-class uniform negative tie at $-1/512$ also returns TFF. Two decisions separate under the older directed audit and the equality needs the [sparse exact test](tc-sparse-ties.md). A nonfinite cutoff stops the call. A missing, inverted or nonfinite interval goes to repair. The [cross-language replay](../artifacts/tc-decision-sprint/lean-restarts.log) compares the executable decision definitions with Python. A successful comparison on examples alone cannot prove the numerical bounds.

See the [reproduction guide](../artifacts/tc-decision-sprint/README.md) for commands, input checks, source versions and review scope.
