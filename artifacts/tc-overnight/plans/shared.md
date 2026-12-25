# Prospective shared-weight trial

Locked before the new activation captures and error tables. [Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) asks about a wider family of finite-rate models. This trial examines a concrete serving constraint. One stored projection must serve two input populations. A calibration with separate weights for the two populations is an informative lower bound and is not a valid deployment.

## Two products

Use the same frozen Qwen2.5-0.5B, verification pins, tokenizer, prompt budget and [MMLU revision](training.md) as the selection trial. Use only the validation split, disjoint from selection. Select four rows from each of eight subjects in each group, in file order.

* Group 1 uses abstract_algebra, astronomy, college_computer_science, college_mathematics, college_physics, electrical_engineering, machine_learning and high_school_statistics.
* Group 2 uses business_ethics, high_school_european_history, high_school_world_history, jurisprudence, philosophy, professional_law, sociology and world_religions.

One activation column per prompt at the final answer cue. Use FP32 forward passes and round the inputs of each projection once to BF16. Retain the checkpoint BF16 weights as stored. For $j=1,2$ the exact target is $W X_j$, and error is squared Frobenius distance from that target, summed across all entries. Project only the linear part. Any identical full precision bias cancels. Test a fixed layer at a time with the same underlying floating model. Do not feed changed outputs into later layers.

Register the entire census of seven dense maps per block in blocks 0 through 23, including the broad gate and up projections. The names are q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj and down_proj. Charge reused activation processing only once if actually shared. Report all eligible, ineligible, infeasible, degenerate and capped cases. Keep an independent view by projection family. Test layers 0 and 12 first to validate the implementation. All calibrations reuse the same two groups. The 168 projections are not independent task samples.

## Quantizer and accounting

The inner and outer transforms are the identity. Use a symmetric signed INT4 grid from −7 to 7 on each weight row. Two scale prescriptions are allowed. Round the row maximum magnitude divided by 7, or 7/8 of that quantity, to nearest binary16, ties to even. For an all-zero row use 1. Clip to the finite positive binary16 scale range (including subnormals). Rounding followed by saturation to the code endpoints uses nearest even for exact ties. For each activation column use symmetric signed INT8 from −127 to 127 with the same positive-scale convention and divisor 127, without the 7/8 choice. Each shared weight row costs $4d+16$ bits, each supplied column $8d+16$ bits. Reserve the unused most negative code. These are fixed-length logical payloads before padding. The selected scale is stored, so no offline recipe flag is needed. No residual, learned transform, real-valued correction or separate second weight is allowed. Use exact products of the represented numbers for the two distortions, independently of accumulation in any deployed hardware.

Measure three policies.

1. **Tiled deterministic.** The clipping prescription is common to each contiguous 64-output group, including a short last group. Per-row scales still differ. The small case is at most 16 such groups. This bound is visible from dimensions before calibration. Apply the solver to larger maps as well, subject to the work ceilings. Compare a single global choice and independently minimized tasks.
2. **Row deterministic.** Allow each row to choose separately. Compute the entire Pareto frontier where feasible, including unsupported points. A computation cap is not a certificate of infeasibility.
3. **Expected loss.** Allow a joint distribution over complete weight encodings, with a single realized copy for both products. The calibration can randomize before deployment. Charge policy state separately if the recipe must be retained. A guarantee in expectation is distinct from one for both realized products.

For every nonempty exact frontier record both endpoints, counts of crossed preferences and nondominated points, breakpoints and reconstruction information. Test equality at both ends, budgets just below the feasible endpoint, the two common baselines and the middle of the interval. Check a true conflict analytically and an example outside the stated restrictions. Preserve sufficient information for independent replay of every issued curve without a model. Use integer or rational decisions. Pin the tables so an exact replay need not reveal raw prompts, model weights or activations.

## Resource plan

Allow at most 1,000,000 resident frontier points and 50,000,000 expanded states per projection in the exploratory deterministic solver. Check before each expansion. Retain reconstruction bits or reconstruct from the saved choices in a repeat. Record which applies. Report construction, pruning, verification, query cost and storage separately, including the cost of evaluating candidate clipped products. Time a direct evaluation of both fixed alternatives. On small cases compare with an exhaustive table-based search, on the same measured inputs. Never claim faster inference from a better frontier. Up to 2.5 hours of single-worker CPU for this branch with a 09:50 UTC new-work stop. Any extension of the numerical model is a separate task with a separate label.
