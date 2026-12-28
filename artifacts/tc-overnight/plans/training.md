# Prospective selection test

Locked on 23 December 2026 before running the overnight model. This is a matched-checkpoint test of the diagnostic in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). The rank and update tests have different endpoints. No claim about fine-tuning accuracy or training trajectories will be inferred from either.

## Inputs and scope

Use the existing Qwen/Qwen2.5-0.5B base weights at `060db6499f32faf8b98477b0a26969ef7d8b9987`. Check the six digests in [the prior capture](../../tc-decision-sprint/c-capture.json). Load as FP32, evaluation mode, no dropout or KV cache. Use the actual tied embedding for the full model. The readout feature uses a separate conceptual copy of the output weight, following Proposition 1.

Use the public [MMLU all configuration](https://huggingface.co/datasets/cais/mmlu/tree/c30699e8356da336a370243923dbaf21066bb9fe/all) as a task bank for supervised response selection. The test split supplies a candidate pool, never an estimate of performance after training. Preserve subject and split order from the parquet files.

| File | SHA-256 | Use |
| --- | --- | --- |
| dev | `2b19bde1ed8ca6b482fb283abc90e8e0d9d228947029c0b91795d64b28b3bc3f` | query |
| test | `74a41822ce7d3def56e1682f958469c04642a5336a5ce912fa375fdb90fb25d7` | candidate |
| validation | `66cdf0b090ccb657d18d13cd81e31fdc55c3467da9642ffb178653268a97c8ef` | reserved for quantization |

Use abstract_algebra, anatomy, business_ethics, machine_learning and world_religions for development and control checks only. Withhold all other 52 subjects. They are unseen by the diagnostic design. Exposure during model pretraining is unknown. Before any new selection outcomes, choose a uniform 26-subject audit from the 52, using OS randomness and saving the realized permutation. Do not rerandomize. The 26 remaining subjects are the final test. In each subject take the first dev question as query and 64 distinct test indices ordered by the SHA-256 of ASCII `tc-night-v1/{subject}/{local_zero_based_index}`, ascending with original index breaking ties. Keep all subjects and all failures in the accounting.

Predict the one correct answer token, using the actual four alternatives and the A, B, C, D verbalizers. Use an ordinary question, four labeled options and an answer cue. Limit the prefix to 64 tokens, apportioning available space across the question and four options, retaining the option markers. Specify tokenization exactly in the input generator before scoring. Measure truncation. This represents short, standardized single-response training pools with finite labels and repeated tasks. It is a deliberately narrow SFT workload. Include the label-only order (query label first, then row index) to detect label shortcuts. Use the same reference gradient for the label control.

## Decisions fixed in advance

Use cosine against the query gradient with fixed tie order by candidate position. Score all model parameters using unprojected gradients of the next-token negative log likelihood. Use the corresponding output-only cosine for the cheap ranking. The reference is the numerical full-gradient implementation. Check the full contraction against explicit gradients on development examples, including the input/output cross terms. A zero denominator, malformed value or exhausted measurement budget cannot count as a success.

* **Ranking.** Primary top-16 recall at least 12/16. Separately test the entire order by Kendall $\tau\ge1/2$ with ties resolved above. Also report exact set and order recovery.
* **Update.** On the two top-16 selections, take the mean of the actual full model gradients and subtract the full 64-row mean from each. Primary target cosine at least 0.80. Also report raw cosine and exact set identity. Centering follows the rationale of [Appendix F.2](https://arxiv.org/html/2610.03702v1#A6.SS2), using a known finite pool and one batch containing the complete selection. An undefined direction is a miss.
* **Joint.** Top-16 recall and centered direction must both pass. Preserve the two marginal outcomes even when only one fails.

## Gates and error budgets

1. Before scoring a single final subject, test the 26 audit subjects in full. Separately for the four endpoints (top-16, Kendall, centered, joint), authorize head-only on all remaining subjects iff no pilot subject missed that endpoint. Otherwise fall back to full on all remaining subjects. For a fixed bank with at least 6 misses, the chance of seeing none in the pilot is at most $\binom{46}{26}/\binom{52}{26}=0.011309$ rounded up. Thus with at least 95% simultaneous confidence every authorized endpoint has at most 5 misses among 26 future tasks. This is a randomized finite-bank guarantee, not a promise to an individual or a new distribution. Only the audit subjects enter the authorization. The full reference on the rest is for evaluation.
2. Separately test an individual top-set check after provisional head scoring and before releasing any selection. Use an independent uniform sample of 10 provisional insiders and 22 outsiders, plus the full query. Accept recall at least 12/16 iff at most one sampled outsider–insider inversion occurs under the full order. Check the worst-case finite-population bound before reliance. Charge 32 full candidate probes on pass and complete all remaining rows on abstention. Save the random priorities before measuring gradients. The target is at most 5% probability of a false pass per fixed panel, not 5% conditional on a pass.
3. For a distinct, genuinely pre-ranking Kendall test, draw 16 pairs independently with replacement, each uniform among the 2,016 unordered pairs of distinct indices. Compare only those full and head scores. Approve iff all agree. An order with $\tau<1/2$ passes with probability below $(3/4)^{16}$. Charge every distinct full probe and the query. Finish all unscored candidates on fallback. Do not add the costs of separate rules as though they ran together.

Use a head-always and full-always comparison. Record coverage, wrong assurances per attempt, wrong among passes, abstentions, task IDs, overlap, centered and raw direction, and charged time. Include a second request averaging the first four dev gradients as a stress control where feasible. Keep its results outside all primary gates, and separately disclose how many requests were run. Any additional gate designed after viewing development results will be labeled and independently frozen before use. No rule may be tuned on the 52 withheld subjects.

## Budget and order

One CPU worker on Spark. Allow up to 4,500 primary example evaluations per pass including development, and an additional 900 for boundary checks, alternate requests and calibration. Up to three full and three head passes on the frozen bank, including timing and verification, and three additional paired timing rotations on at most eight subjects selected by audit order. Compute the centered reference independently of the screening policy. Charge any need to compute it in an audit but exclude diagnostic evaluation of an already issued decision. Charge tokenization, setup, full probes, verification and fallback separately. Use the same resident model and data conditions. For a trace-derived schedule state exactly which calls were simulated, with no extrapolated wall-time win. Include cold setup and a direct full-gradient baseline that can reuse work. Repeated requests with identical candidates may reuse feature state only if charged and identified.

Budget up to 7.5 hours of single-worker compute for selection, with stage stops and 09:50 UTC the latest new-work cutoff. Test the five development subjects as needed. Run the 26 audit subjects before the 26 final subjects. Within each group use saved permutation order. If a stage cannot finish, report incompleteness, do not condition favorable results on omissions and do not reroute to the coordination host.
