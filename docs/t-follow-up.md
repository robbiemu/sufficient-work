# Training-data cutoff follow-up

The earlier T replay found little room for paying per-query screening costs before a shared dense pass. This follow-up examines what the cutoff needs to know, tests shared information at fixed pivot reads, and compares checkpoint reuse with a fresh reverse pass. The comparisons cover real-arithmetic certificates, matched working-precision timings, and independently checked boundary cases.

| Question | Result | Evidence |
| --- | --- | --- |
| What must a head screen retain? | In the deterministic named-row model, a bounded-logit family at a strict zero cutoff requires one in sixteen class rows in the worst case, even with both normalizers and weighted centroids. With a bounded feature inner product, named validation probabilities and an exact cached candidate normalizer, inverse-margin row scaling is sharp in order. | [Class-row proof](../records/2883cbc9-e333-4110-8309-3e234f575d07.md) · [Independent review](../records/a868efc2-6505-49b7-9ead-961b8fcb82af.md) |
| Can fixed mixed moments close the gap? | Relative uniform approximation controls the ambiguity of fixed smooth summaries. Low-rank partition moments suffice on exact small-radius controls. Even with free projected sums, the online residual envelope certifies zero pairs on the public model panels. | [Smooth-summary proof](../records/c62ffe3b-5f0e-4c26-9ef7-1e87d3a88936.md) · [Moment experiment](../records/72789763-b1d1-485e-8a81-088d1e33a172.md) |
| Can shared class probes repay their setup? | Compacted shared staging beats shared FP32 dense in 31 of 32 initial tuned bundle comparisons. For four or sixteen queries, it wins 11 of 16 tuned comparisons against the fastest tested dense scorer with zero observed FP64 disagreements. | [Shared pivot results](../records/d9afdea2-9872-456c-acba-c515310bd8e6.md) |
| Does the mean validation gradient yield a stronger screen? | Combining the pivot contributions preserves cancellation. Grouped screening wins all 16 tuned comparisons even against the fastest tested dense scorer. | [Aggregate alignment](../records/a8714f86-1f02-4030-89f5-ebd8e24758ac.md) |
| Does faster arithmetic preserve decisions? | Reduced precision can change cutoff decisions. Separating positive label-tail terms repairs a saturation failure in direct FP64. A symbolic test decides exact ties for rational head inputs and a rational cutoff. | [Numerical results](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md) |
| Does a saved reverse pass repay its refresh? | The changed-gate interval saves reverse arithmetic. On Spark CPU at width 192, the scalar maximum method repays its complete trajectory at the median and upper cutoffs. Fresh full scoring wins the width-384 trajectories and every CUDA query comparison. | [Checkpoint reuse](../records/b5176338-ee9f-43f1-895d-0a97d56e7a8e.md) |

## Dense timing at matched decision agreement

Each count compares screen time, including its plan, with the fastest tested dense time on the same panel, query bundle and cutoff. Dense timing assumes resident packed weights where applicable. The second comparator limits eligibility to runs with zero recorded disagreements with the FP64 reference. This selection is retrospective on these panels.

| Screen and cutoff | Wins against fastest dense | Wins against fastest dense with zero FP64 disagreements |
| --- | ---: | ---: |
| Independent-query staging, tuned | 4/16 | 11/16 |
| Independent-query staging, zero | 0/16 | 0/16 |
| Mean-gradient screening, tuned | 16/16 | 16/16 |
| Mean-gradient screening, zero | 0/16 | 2/16 |

On GPT-2/WikiText with sixteen independent queries at offset 0 and the tuned cutoff, staging took 17.73 ms and agreed with FP64. The fastest dense variant took 7.20 ms with 113 differing decisions. The fastest dense variant with zero disagreements took 20.07 ms. [Staging details](../records/d9afdea2-9872-456c-acba-c515310bd8e6.md)

The guarded dense precision replays are experimental screens with stated backend arithmetic assumptions and FP64 fallback for unresolved decisions. The exact-real termination argument for rational inputs uses symbolic tie detection and adaptive outward evaluation. [Numerical assumptions and exact tie argument](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md)

## Cross-branch findings

The K-to-T weighted centroid preserves a first joint moment. The new exact families preserve this moment, both normalizers, and the candidate-logit marginal while changing the strict cutoff result. The missing quantity is the mixed exponential partition. Geometry can certify the cutoff when it controls that quantity or bounds its effect at the requested margin. [Row-probe and summary proof](../records/2883cbc9-e333-4110-8309-3e234f575d07.md)

T1's factorization into feature products and validation residuals transfers to T2 in two ways. A set of independent cutoff decisions can share candidate logits and a dense fallback. A single cutoff on alignment with the mean validation gradient can also share the signed contribution before bounding the tail. In Qwen/CPython at the tuned sixteen-direction cutoff, that scalar screen took 7.21 ms including the measured plan versus 25.25 ms for packed dense, accepting 30 of 1,152 candidates and deferring 31. [Scalar cutoff replay](../records/a8714f86-1f02-4030-89f5-ebd8e24758ac.md)

For width 384 at the median cutoff after one update, the T3 energy certificate defers just 6–14 of 597 examples. Fresh full scoring is faster on the fully charged trajectory. At width 192 and the upper cutoff, the scalar maximum variant won all 63 paired timing trials across three seeds on Spark CPU, with ratios of full scoring time to reuse time between 1.025 and 1.049 across the seed medians. [Direct trajectory](../records/b5176338-ee9f-43f1-895d-0a97d56e7a8e.md)

## Reproduce

The two frozen head suites use Qwen2.5-0.5B and GPT-2 with 1,152 held-out token positions per domain from WikiText-2 and CPython. Both use disjoint validation and threshold-tuning document sets from the same corpus recipes. Tokenizers can yield different selected parents across heads. Stress tests additionally use the original shifted trace and a pinned digits archive. [Qwen manifest](../artifacts/tc_spark_public_trace_manifest.json) · [GPT-2 manifest](../artifacts/tc_t_gpt2_trace_manifest.json) · [Original trace manifest](../artifacts/tc_spark_trace_manifest.json)

GPU runs used NVIDIA GB10 with PyTorch 2.11.0+cu130 and NumPy 2.3.5 in the fixed arm64 image `lmsysorg/sglang:v0.5.17-cu130-runtime`, image ID `sha256:60cd35a0f8d4c88d5f3e090ae7a6a0d9a4792747222fb980219b22faf394b489`. The replay records give timing scope, exact audit commands, setup costs, and held-out query IDs. The packed JSON artifacts retain samples and cutoff decisions. The exact proof and witness scripts use the Python standard library.

```sh
python3 scripts/audit_tc_t_alignment_independent.py
python3 scripts/exact_tc_mean_gradient.py
python3 scripts/audit_tc_t2_rational_ties.py
python3 scripts/compare_tc_t2_dense_accuracy.py
ruby scripts/build_map.rb --check
```

[Research map](../investigation/README.md) · [Previous T and C replay](tc-investigation.md)
