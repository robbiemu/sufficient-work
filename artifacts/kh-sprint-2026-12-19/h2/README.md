# A fixed INT4 mask across two Qwen layers

**MLP down satisfied the finite-panel error and cost targets. Plain Walsh was cheaper and also qualified.** All 15 distinct evaluated MLP masks passed the error gates. Dyadic signs had slightly higher held-out aggregate error than plain on each of the four layer/domain cells. On the separate attention bank every cell failed the parent regression limit against every comparator. This answers the [H2 question](../../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) for the stated MLP input class without showing a benefit to searching for signs. It leaves the larger reliability question across projection types open.

## Inputs, policy and split

The [plan](plan.md) was saved locally before fitting or scoring this checkpoint. It has no independent timestamp. Targets were informed by a reaggregation of the [earlier 0.5B experiment](../../../records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md). Qwen2.5-1.5B-Instruct revision `989aa7980e4cf806f80c7fef2b1adb7bc71aa306` supplied the original BF16 weights widened to FP32. With FP32 CPU eager attention we captured the unmodified inputs to the bias-free down and attention output projections in zero-based layers 12 and 4. Loading only decoder blocks 0–12 suffices for these hooks. The loader rejects missing or mismatched tensors and permits unused weights only from later decoder blocks. All four tested matrices were checked against the checkpoint.

Each [seeded parent](../../../scripts/capture_hadamard_corpus.py) contributes one 61-token window. The model consumes the first 60 tokens and we score positions 48–59. From 600 eligible WikiText-2 training articles and 662 eligible CPython 3.12.10 library files, calibration used the first 24 of each in seeded order. We excluded one repeated model input, giving **576 prose and 637 code** evaluation parents. Parent IDs and hashes of the 60-token inputs are unique over both splits. There are 576 calibration vectors and 14,556 test vectors per site, with 12 correlated observations per parent. The [manifest](capture.json) contains the source, input and array hashes. No corpus or model files are redistributed.

There is **one 128-sign vector across both layers** for all 70 groups of the 8,960-wide MLP input, both domains and all tokens. A second, separate experiment fits one vector across the 12 groups of the 1,536-wide attention input in both layers. For a group $x$, let $R=H_{128}\operatorname{diag}(s)$ use the orthonormal Walsh matrix, $y=Rx$, and $z$ the FP32 rounding of $y$. In all arms use the [same stored-step quantizer](../../../scripts/replay_hadamard_practical.py). The step is the FP32 product of $\max |z|$ and the FP32 value of $0.90/7$. Multiply by the FP32 reciprocal, round to nearest with ties to even and clip to $[-7,7]$. Zero peaks return zeros. The implementation handles positive step underflow and nonfinite reciprocals. Reconstruct from the stored step and integer codes in binary64.

The full layer output reference is $Wx$ on the whole vector, computed in binary64 with the widened original matrix. The score is the squared norm of $W$ applied to the concatenation of $R^\top(\hat y-y)$ across groups. Coding the activations is the only low-bit intervention. There are no weight changes, second passes at runtime, escapes or post-test mask changes. This measures local layer error, without simulating propagation through a quantized decoder.

## Measured calibration

Start each selector from the same prepared calibration inputs and weights. Dyadic signs use the [repository selector](../../../scripts/replay_hadamard_signs.py) with $\sqrt{2\log(2g\cdot128)}$ for $g$ group rows in the bank. The selection implementation uses floating-point scores. We evaluate the true calibration layer SSE of its mask. Each search independently scores plain Walsh plus every random draw and takes the first minimum of total SSE across both layers and domains. Nine PCG64 seeds, in order, are 104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661 and 308081. The two budgets use the same prefixes and the trials are paired. Plain is also timed alone.

All arms pay for preparation, construction or draws, all scoring, winner selection and the [stored-input squared-crest audit](../../../scripts/replay_hadamard_layers.py) of the chosen mask. All passed that audit on calibration. The integer ceilings were 34 over 80,640 MLP group rows and 31 over 13,824 attention group rows. This check concerns the activation peak only. Search winners would have stayed in the comparison on failure.

The [fit archive](fit.json) was saved, hashed and copied off the measurement host before launching evaluation. Pilots gave an initial draw count. Alternating arm order over nine seeds gave adjacent counts on either side of the dyadic median in both banks. One Spark CPU thread timed each warm fit. Below are medians and min–max times in milliseconds. All nine pairs in each lower bracket favor search and all nine in each upper bracket favor dyadic.

| Bank | Random draws in addition to plain | Dyadic | Search |
| --- | ---: | ---: | ---: |
| MLP | 2 | 3177.5 [3169.6–3180.4] | 3010.9 [3008.6–3013.0] |
| MLP | 3 | 3181.5 [3178.9–3186.1] | 3935.9 [3935.1–3938.2] |
| Attention | 2 | 463.3 [462.9–464.0] | 393.6 [392.9–394.6] |
| Attention | 3 | 463.1 [462.3–463.9] | 515.2 [514.0–516.8] |

Plain medians were 1172.8 ms and 151.5 ms. Common input installation was 76.8 ms for MLP and 13.7 ms for attention. Including pilots, all repeats and installation took 137.82 s and 18.91 s respectively. Common capture including verification took 585.01 s internally, 587.82 s for the process. Complete fit and holdout processes took 156.85 s and 403.49 s. Each process ran separately. The validation below was outside the timed selectors.

## Frozen error tests

Aggregate error is total output SSE divided by total reference energy. Token error is squared output residual divided by that token's reference energy. The p99 is nearest rank. Caps are 1.5% aggregate, 2% p99 and at most 0.1% of tokens above 3%. Separately, against **each** of 18 search winners and plain, allow at most 1% extra SSE, 2% extra p99, and at most 5% of parents above 10% extra parent SSE. The ratios in the last three columns show the worst comparator for each metric independently. The parent column gives the maximum count of parents above 10% and the worst individual parent ratio. Parent totals cover all 12 tokens. Thresholds are applied before rounding these displays.

| Bank, layer | Domain | Aggregate | Token p99 | Token max | Tokens above 3% | SSE ratio | p99 ratio | Parents and max ratio |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MLP 12 | Prose | 0.9115% | 1.1501% | 1.2567% | 0 | 1.00060 | 1.00615 | 0/576 · 1.0840 |
| MLP 12 | Code | 0.8812% | 1.1190% | 1.2683% | 0 | 1.00306 | 1.00365 | 0/637 · 1.0952 |
| MLP 4 | Prose | 0.8121% | 1.1151% | 1.2572% | 0 | 1.00145 | 1.00737 | 0/576 · 1.0813 |
| MLP 4 | Code | 0.8227% | 1.1093% | 1.2191% | 0 | 1.00112 | 1.00163 | 0/637 · 1.0923 |
| Attention 12 | Prose | 1.6754% | 2.7689% | 3.9152% | 28 | 1.00498 | 0.99052 | 116/576 · 1.5080 |
| Attention 12 | Code | 1.6324% | 2.9429% | 4.4566% | 59 | 1.01571 | 1.00948 | 126/637 · 1.5395 |
| Attention 4 | Prose | 1.0936% | 1.7328% | 2.2915% | 0 | 1.03117 | 1.01719 | 139/576 · 1.4760 |
| Attention 4 | Code | 1.1322% | 1.7914% | 2.6280% | 0 | 0.99228 | 1.00332 | 108/637 · 1.5653 |

**Counterfactual.** A post-test comparison of every distinct selected mask against every other retained mask gives 15/15 MLP and 0/8 attention masks passing the error gates over all cells. The 18 searches yield 13 distinct MLP winners, and seven attention winners including plain. Dyadic reduced MLP calibration SSE by 0.156% versus plain but increased held-out SSE by 0.0227%, 0.2261%, 0.1382% and 0.0112% in table order, 0.1024% pooled. It won the pooled comparison against just one of nine searches at each budget. On attention it improved pooled SSE against plain by 0.1370% while still failing the tail tests. A mean-only comparison would obscure those failures.

**One token and one boundary.** On `Lib/concurrent/futures/__init__.py` position 49, layer 12 MLP, dyadic gave 1.0531% squared relative error versus 0.7453% for seed 232003 at both budgets. That is a 41.3% relative increase on a token even though all MLP document and absolute gates passed. On layer 4 attention code, dyadic beats every search on aggregate SSE but loses the parent gate against every one.

**Reuse.** The finite holdout is a census of the remaining fixed windows. All 192 parents from the earlier fixed-clip fresh evaluation appear here. Removing those parents leaves 480 prose and 541 code parents. In this sensitivity check MLP still has zero parents above the 10% threshold, worst SSE ratio 1.002978 and worst p99 ratio 1.008731 or less. This is evidence for disjointness from calibration. It cannot establish independence from prior exploration, checkpoint training, different windows or untested domains. The budget is specific to this CPU, scoring implementation and set of seeds.

## Checks and reproduction

Portable checks from the checkout root need only the Python standard library. The verifier exposes all comparator metrics with `--json`. The [independent replay](independent.py) regenerates the candidate masks, checks order and artifact links, and recomputes the gate comparisons on the archived binary64 scores with integers. The separate [sensitivity check](sensitivity.py) also reads the two earlier score archives.

```sh
h=artifacts/kh-sprint-2026-12-19/h2
python3 -B "$h/verify.py"
python3 -B "$h/independent.py"
python3 -B "$h/sensitivity.py"
```

For regeneration, use an isolated Spark workspace with safe headroom. Use the public [checkpoint files](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct/tree/989aa7980e4cf806f80c7fef2b1adb7bc71aa306) `config.json` and `model.safetensors` under `checkpoint`. Under `data` put [tokenizer.json](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct/resolve/989aa7980e4cf806f80c7fef2b1adb7bc71aa306/tokenizer.json), [wikitext-train.parquet](https://huggingface.co/datasets/Salesforce/wikitext/resolve/b08601e04326c79dfdd32d625aee71d232d685c3/wikitext-2-raw-v1/train-00000-of-00001.parquet) and [Python-3.12.10.tar.xz](https://www.python.org/ftp/python/3.12.10/Python-3.12.10.tar.xz). The [capture script](capture.py) verifies the file hashes. The environment used Python 3.12.3, PyTorch 2.13.0+cu130 on CPU, Transformers 4.57.6, Tokenizers 0.22.2, NumPy 2.5.1 and PyArrow 21.0.0. Start from the checkout root with new output paths.

```sh
h=artifacts/kh-sprint-2026-12-19/h2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false
python -B "$h/capture.py" checkpoint data bank
python -B "$h/measure.py" fit bank fit.json
sha256sum fit.json
python -B "$h/measure.py" test bank fit.json --scores scores.jsonl.gz
```

The stored files pin a specific run. Timings in a recapture change the manifest digest and can change the adjacent brackets. To check the archived scores directly with regenerated arrays, first match every array hash to [capture.json](capture.json). Give the checkers a fresh directory containing those arrays and the archived manifest. They reject an altered array or manifest. The score checks use an explicit parity matrix, project both the decoded and clean activations, and form $W\hat x-Wx$ directly.

```sh
python -B "$h/check_projection.py" archived-bank "$h/fit.json" "$h/scores.jsonl.gz"
python -B "$h/all_outputs.py" archived-bank "$h/fit.json" "$h/scores.jsonl.gz"
```

The [spot replay](projection.json) matched 1,334 held-out mask/token pairs including the largest relative error for every selected mask and cell. Maximum relative SSE discrepancy was below $2.6\cdot10^{-15}$. It checked 276 calibration group/mask crest examples by integer arithmetic and recomputed the full calibration score for dyadic, plain and the first seed's three draws. The remaining calibration crest checks are those of the original timed implementation.

The subsequent [exhaustive replay](all_outputs.json) checked all 669,576 held-out mask/token scores and 58,224 reference energies, plus all 29 distinct calibration candidates per bank. It recovered all 36 random-search winners. The maximum absolute difference divided by the archived value was below $3.7\cdot10^{-15}$ for held-out SSE, $2.8\cdot10^{-15}$ for reference energy and $3.6\cdot10^{-16}$ for aggregate calibration SSE. The acceptance tolerance was $10^{-10}$. The two check processes took 10.12 s and 290.07 s. They share the original pinned tensor files, so neither is a second activation capture or a separate implementation of the dyadic sign chooser.
