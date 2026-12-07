# Independent review of repeated layer-zero seals

The two growing histories reproduce on checkout `cd2a99f71a3226c7a119c3f5137653f484e9cf67`. At pressure 0.02 the staged reader paid fewer external 128-byte lines on every one of the 385 PG-19 calls and 385 RULER calls. At 0.005, its key reads also improved on every call, while additional value purchases gave PG-19 a positive paired p95. The byte figures below include the full raw writer, the serving index, its 128-row seals and the two groups. Lifetime totals omit the unused packed V publication in both arms.

| History and key pressure | Strict wins | Paired p95, staged minus complete | Complete lifetime | Staged lifetime | Saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 26493, 0.005 | 355 / 385 | +5,120 B | 788,173,312 B | 776,721,280 B | 11,452,032 B |
| RULER 41, 0.005 | 383 / 385 | −9,088 B | 625,325,312 B | 615,669,504 B | 9,655,808 B |
| PG-19 26493, 0.02 | 385 / 385 | −5,376 B | 788,173,312 B | 769,816,704 B | 18,356,608 B |
| RULER 41, 0.02 | 385 / 385 | −17,280 B | 625,325,312 B | 610,660,608 B | 14,664,704 B |
| RULER 40, overlapping calibration archive, 0.02 | 64 / 64 | −19,200 B | 217,423,744 B | 214,156,288 B | 3,267,456 B |

I regenerated 834 layer-zero query positions from the pinned checkpoint with MLX 0.32.5 on Apple M3 Max. Pre-RoPE K, post-RoPE K and V matched the capture at every position. The 64 original archived Qs also matched byte for byte. The new Q files reproduced the published SHA-256s, including `350b94d8…` and `22b43aad…` for the growing histories. On CPU with Python 3.12.10 and NumPy 2.5.5, I reproduced the baseline, fixed-prefix PG-19 and opt-in archive receipts byte for byte. The complete 0.02 holdout receipts matched byte for byte as well. My 0.02 archive replay also forced its offset-14 retry and otherwise matched every field in the primary receipt.

The calibrated pressure changed only the stopping threshold on eight-line key purchases. The predeclared grid of 0.0025, 0.005, 0.01 and 0.02 had PG-19 calibration paired p95s of −5,888, −14,592, −22,784 and −28,160 B. The corresponding RULER figures were −1,536, −8,704, −15,872 and −18,432 B. The last pressure beat 0.005 on all 66 calibration calls. The two 385-call sources are distinct from this calibration panel, and the earlier 0.005 outcomes were known before this grid was frozen. The archive shares 11 of its Q offsets with the calibration panel, including four identical pre-seal decisions.

PG-19 offset 184 shows how the gate affected the sign. At 0.005 the key bill saved 1,536 B and the reader bought 33 more V records than the exact-key control, for a net loss of 6,912 B. At 0.02 it opened 584 residual lines instead of 856. The 34,816 B reduction in key reads paid for 23,808 B of additional V relative to 0.005. The call ended 4,096 B below the complete control. When the native sealed prefix stays fixed and the exact raw tail grows over the same 385 PG-19 inputs, 0.005 still loses by 4,736 B at paired p95 and saves 12,064,128 B across the lifetime. The original PG-19 total has one tied call and 29 strict losses.

I independently added the six complete-format prices, shared line charges, per-group raw V acquisitions, and every writer category in the native receipt. Both groups shared the identical chronological bytes and prefill publication points across the policies. Removing unused packed V deletes 1,280,640 B on PG-19 and 996,736 B on RULER from both arms. Choosing the cheaper centered or legacy V gate separately for each KV group makes the complete comparator 6,144 B cheaper over PG-19 and 256 B cheaper over RULER. Every 0.02 holdout call still wins under that oracle. Both paired p95s stay the same.

An independent dictionary keyed by complete token ID, both pre-RoPE K rows and both V rows matched every ID and the exact prototype words at every seal in both table sizes. The top-24 protected pairs stayed fixed during decode. With 16,384 slots, the three PG-19 decode seals appended 21, 8 and 6 classes. RULER appended 19, 9 and 4. Only one new class at each holdout's first seal came from a generated token. The remaining new classes at that seal came from carried prompt rows. All newly admitted classes at the next two seals came from decode, whereas all ten classes at the archive's only decode seal came from carried prompt rows. [Exact class IDs, native positions and appended-word digests](append.json)

All accepted six-head outputs in both groups passed the 0.05 weighted value-RMS gate. At 0.02 the largest directed bounds were 0.049999843 on PG-19 and 0.049996528 on RULER. The largest dense-audited normalized errors were 0.032101087 and 0.031374945. No ordinary call retried. An alternative dense contraction and weight/energy sum at eleven representative queries, including both worst-observed heads, reproduced the observed errors of 67 distinct emitted group vectors to within `6.18e-16`. [Independent loss check](loss.json)

At archive offset 14, the opt-in 0.005 retry runs the dense numerical branch against available native operands. I separately read the raw writer's 128-byte header, all 47,616 B of chronological IDs, group-1 K and V for all 3,481 prototypes, and the 64 raw tail rows. The resulting 23,872 group-1 K rows and V rows exactly matched native capture. The independent backing bill was 1,862,784 B. Feeding the reconstructed words to the retry reproduced output digest `4cbc9862be08614857563853d6089033c2df041ede60c6e2b8ba3215826a6caa` and all six directed bounds. An incremental completion would need 545 unopened lines and 2,992 unopened value records, or 835,712 B given resident state. The gate and fallback are replayed CPU numerics under a modeled external boundary. [Literal retry check](retry.json)

This establishes the repeated-seal comparison on two specific native layer-zero traces and the centered value policy. It leaves the original K4a cohort-wide key-budget criterion, serving latency, bounded-scratch external traffic, approximate autoregressive trajectories and sublinear key retrieval open.

## Reproduce

Use the repository checkout as the working directory. The growing writer imports a repository-relative exponent artifact. Direct new outputs to a scratch directory. Set the variables below to absolute paths. Use the archived packet for the review code and a writable extracted packet for input receipts. Decompress the trial, writer screen and pressure receipts into the extracted packet, copy the four Python sources there, and include the regenerated queries directory. Use that extracted path for both packet and pressure_receipts, with the compressed stage-centered calibration receipts still present. The [packet README](../README.md) lists the pinned native inputs and Python modules. The only GPU step is `capture_q.py`. Before it runs, check the packet's original `SHA256SUMS` digest `101c1b3e4dd7f09c63ee2f3c90adf955c318f1d904dacc271b9b28a312f702a2`, baseline source `329ee35a4874c9513783e3649a2e9793777171b0f6f086e1e3648a715c27cbcf`, parameterized source `3fb58b15091aa5162b26bda91fea22da4b5178ec30b1aeb2b95f063d11fad7f7` and baseline summary `33d693dc9f097bff1a55c94fa5c82632af610058611f8621fd0ca8384ce41eb6`.

```sh
cd "$repo"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy "$python_bin" -B "$review/review_costs.py" "$repo" "$packet" "$pressure_receipts" > "$scratch/costs.json"
rtk proxy "$python_bin" -B "$review/review_append.py" "$repo" "$packet" "$inputs" "$archives" > "$scratch/append.json"
rtk proxy "$python_bin" -B "$review/review_retry.py" "$repo" "$packet" "$inputs" "$archives" > "$scratch/retry.json"
rtk proxy "$python_bin" -B "$review/review_loss.py" "$repo" "$packet" "$inputs" "$archives" "$scratch"
```

The two pressure-0.02 holdout trial SHA-256s are `b3a5ab5fe34d8c81b857c36f3b5b22203c8d145ba093116cedd4b609cdfee971` and `7a717427511efc9a7e3e1d0028cc2c13fc4cb256709cc23912abe35727ccceb4`. The reduced ledger lists every 0.005 non-winning call with its key and value components. [Independent accounting](costs.json)
