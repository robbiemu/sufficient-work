# K3 and ReKV summary sprint

The near-32K Qwen2.5-1.5B operands come from the [fresh-continuation manifest](../kv_decoder_fresh_continuation_manifest.json). The CPU panel uses all four prompts, three layers, two KV groups, and four generated positions for 96 six-head groups. The centered replay reports a separate one-prompt-per-workload screen and held-out split. The raw operands are recovered by the pinned capture procedure. This directory stores results, proofs, and replay sources.

## CPU receipts

| Evidence | Contents |
| --- | --- |
| [Progressive key reader](progressive-025.json.gz) | Bit-exact append backing and six-head 2.5% omission caps with per-group cold key charges |
| [Tighter 1% cap](progressive-010.json.gz) · [0.5% cap](progressive-005.json.gz) | Same packed representation and reader |
| [Uniform precision](progressive-uniform.json.gz) · [First-seal dictionary](progressive-first-dictionary.json.gz) | Changes to precision assignment and the dictionary |
| [Li chronological](li-chronological.json.gz) · [Li spatial](li-spatial.json.gz) | Offline exact-score stopping levels with granted pivot, thresholds, and spatial leaf maxima |
| [Centered value summaries](centered-streamed.json.gz) · [Fully packed comparison](centered-packed-kv.json.gz) | Actual BF16 return checks, spent state and weight traffic, and held-out p95 |
| [Progressive output](progressive-output.json.gz) | Exact retained values with packed pair, whole-record and spilled-state prices |
| [Shared floor verifier](verify_kv_refinekv_shared.py) · [Witnesses](rekv-shared-witnesses.jsonl.gz) · [Summary](rekv-shared-summary.json) | Outward verified prices and feasible directed stops independent of the discovery optimizer |
| [ReKV policies](rekv-policies.json.gz) · [Paid smaller boxes](rekv-split-geometry.json.gz) | Matched CPU selectors, logical charges and geometry controls |

Run these commands from the checkout root. Set `captures` to the fresh-continuation capture directory and `out` to a scratch directory. The policy replay uses the captured token-ID files to verify input provenance. The main numerical replays used NumPy 2.0.2. Use Python 3.10 or newer for the spatial-leaf dependency.

```sh
evidence=artifacts/kv-summary-sprint
python3 -B scripts/replay_kv_progressive_key_mass.py "$captures" > "$out/progressive.json"
python3 -B scripts/replay_kv_centered_summary.py "$captures" "$out/centered.json" \
  --all-positions --cell 128 --audit
python3 -B scripts/replay_kv_progressive_key_output.py "$captures" "$out/progressive-output.json" --audit
PYTHONPATH=scripts python3 -B "$evidence/replay_li_levels.py" "$captures" --spatial > "$out/li-spatial.json"
PYTHONPATH=scripts python3 -B "$evidence/verify_kv_refinekv_shared.py" \
  --fresh "$captures" --witnesses "$evidence/rekv-shared-witnesses.jsonl.gz" > "$out/rekv-verified.jsonl"
REKV_REPO="$PWD" python3 -B "$evidence/policy_replay_v2.py" --captures "$captures" \
  --geometry --audit --result "$out/rekv-policy.json"
REKV_REPO="$PWD" python3 -B "$evidence/split_geometry.py" --captures "$captures" \
  --audit --result "$out/rekv-split-geometry.json"
python3 -B "$evidence/replay_refinekv_quartet.py" 16
```

## Spark resident-step comparison

[Input preparation](prepare_spark_inputs.py) pins PG-19 book 5956 and RULER multikey seed 13. Each uses its first generated query at layer 0, KV group 1, and layer 27, KV group 0. The four inputs contain 32,737 or 32,033 causal rows. The independent input receipt contains exact-integer-dot and directed-Decimal dense enclosures.

The device was NVIDIA GB10 with driver 580.178.04, PyTorch 2.11.0+cu130, CUDA 13.0, and NumPy 2.3.5. The run used an isolated container from the local `lmsysorg/sglang:v0.5.17-cu130-runtime` image. It forced Flash SDPA for the dense arm and used the Torch lower-weight and centered-value prototype for the comparison. The server's Nsight Systems GPU-metrics query returned `ERR_NVGPUCTRPERM`. The receipts record wall time and arithmetic checks. [Benchmark arithmetic and scope](benchmark_centered_tape.txt)

| Receipt | Contents |
| --- | --- |
| [Input pins and directed reference](spark-dense-reference.json.gz) | BF16 archive digests and independent dense endpoints |
| [Warm](spark-warm.json) · [Pressure](spark-pressure.json) | All paired samples, certified BF16 words, opened pages, bounds, and appended words |
| [Stages](spark-stages.json) | Paired warm time through the FP64 score, lower-weight and tape prefixes |

```sh
evidence=artifacts/kv-summary-sprint
python3 -B "$evidence/prepare_spark_inputs.py" "$captures" "$out/spark-inputs" "$out/spark-reference.json"

# Run these three commands on the GPU with the four prepared inputs.
python3 -B "$evidence/benchmark_centered_tape.py" "$out/spark-inputs" "$out/warm.json"
python3 -B "$evidence/benchmark_centered_tape.py" "$out/spark-inputs" "$out/pressure.json" --pressure-mib 256
python3 -B "$evidence/profile_spark_tape.py" "$out/spark-inputs" "$out/stages.json"

# Verify saved results on CPU. Use --captures with the prepared inputs to check append words.
python3 -B "$evidence/verify_spark_tape.py" "$evidence/spark-dense-reference.json.gz" \
  "$evidence/spark-warm.json" "$evidence/spark-pressure.json" --stages "$evidence/spark-stages.json"
```
