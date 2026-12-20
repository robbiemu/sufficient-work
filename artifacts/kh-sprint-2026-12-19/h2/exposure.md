# What was held out in the shared-mask test?

**All 1,213 evaluation parents were held out from the 48 calibration parents. All 1,213 had been used in earlier studies.** The [shared-mask result](../../../records/10aa31b6-e270-49f8-9b3c-c2dbc6232c8f.md) is new evidence on Qwen2.5-1.5B for this fixed set of inputs. It cannot establish performance on fresh articles or files. The [plan](plan.md) was informed by the earlier 0.5B work and has no independent timestamp.

The [frozen test](README.md#frozen-error-tests) still gives **four MLP passes and four attention failures**. All 15 distinct MLP masks qualified, including cheaper plain Walsh. None of eight attention masks qualified. The [H2 finding](../../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) concerns measured projection error and calibration cost in a specified input class. [H2c](../../../records/79813252-b561-485c-bcbb-273c83140b4a.md) needs entire new parents outside these pools and calibration, with the next split and rule frozen before fitting. Changing windows or removing one cohort would not supply those parents.

## Earlier use of the evaluation parents

| Prior cohort | WikiText-2 articles | CPython files | Included here |
| --- | ---: | ---: | ---: |
| [Original validation](../../hadamard_qwen_a4_measurements.json) | 96 | 95 | 191 |
| [Original test](../../tc_spark_public_trace_manifest.json) | 96 | 96 | 192 |
| [Fixed clip](../../hadamard_qwen_comparison_model.json) | 96 | 96 | 192 |
| [Additional](../../qualia-sprint-2026-12/h2/runners/hybrid/prepare_cohort.py) | 96 | 96 | 192 |
| [Expanded holdout](../../qualia-sprint-2026-12/h2/runners/expanded-holdout/protocol.json) | 192 | 254 | 446 |
| **Total** | **576** | **637** | **1,213** |
| Previously unused | 0 | 0 | 0 |

The original validation and test together account for **383**. The [earlier sensitivity check](sensitivity.py) dropped just the 192 fixed-clip parents. Its MLP pass on 1,021 parents describes another previously used subset.

The public [sampler](../../../scripts/capture_hadamard_corpus.py) yielded 600 articles and 662 library files. The first 24 per domain served as calibration in both schedules. The [expanded run](../../qualia-sprint-2026-12/h2/runners/expanded-holdout/prepare.py) checked 816 reserved IDs and used the remaining 446. Two Python files from original validation gave identical 61-token windows. At zero-based shuffled rank 104, `encodings/euc_jisx0213.py` repeated `encodings/iso2022_jp_3.py` at rank 71. The current [capture](capture.py) kept the first occurrence of each 60-token input, leaving $1{,}262-48-1=1{,}213$ evaluation parents.

## Sensitivity to the panel

Keep the full-panel masks and all 19 comparators fixed. On the **original 96 test articles** at layer 12 MLP, the nearest-rank p99 is the 1,141st smallest of 1,152 token squared relative errors. Each mask has its own order statistic.

| Mask | p99 | Dyadic / comparator | Article and token at p99 |
| --- | ---: | ---: | --- |
| Dyadic | 1.170006% | 1 | 351, position 51 |
| Plain Walsh | 1.146053% | **1.020900** | 515, position 50 |
| Seed 308081, either budget | 1.133148% | **1.032527** | 422, position 57 |

The dyadic p99 is below the absolute 2% cap, yet exceeds plain by 2.09% and the seed winner by 3.25% **relative** to their p99 values. Both cross the 1.02 ratio limit. Five of the 19 comparisons fail, involving four distinct masks. Seed 308081 chose the same mask at two and three draws. The other failures were 257283 and 282661 at two draws. On all 576 articles the two ratios against plain and 308081 are 0.996276 and 1.003576. The pooled quantile is an order statistic of all tokens, so a pooled pass can coexist with a subset failure.

For context, the same **post hoc** check across all five historical cohorts gives the following maximum dyadic/comparator p99 ratios over plain and the 18 seed/budget labels. Bold entries exceed 1.02.

| Cohort | Layer 12 prose | Layer 12 code | Layer 4 prose | Layer 4 code | Comparisons over 1.02 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Validation | 1.019654 | 1.011169 | **1.024889** | **1.021409** | 4/76 |
| Test | **1.032527** | **1.033105** | **1.023369** | 1.009474 | 10/76 |
| Fixed clip | 1.016506 | 1.009778 | 1.006639 | 1.009003 | 0/76 |
| Additional | 1.010885 | 1.017877 | **1.020950** | **1.027526** | 4/76 |
| Expanded | 1.003993 | 1.003870 | 1.017472 | 1.003167 | 0/76 |
| **Prespecified full panel** | 1.006146 | 1.003646 | 1.007370 | 1.001631 | **0/76** |

Only the comparative p99 gate failed in these subdivisions, in **7 of 20 cells and 18 of 380 comparisons**. The largest ratio was against seed 257283 with three draws on layer-12 test code. The largest aggregate SSE ratio was 1.005117 (rounded) and no parent exceeded 10% extra SSE. Cells share fitted masks, seed prefixes and parents across layers. These counts describe sensitivity to grouping. They do not estimate a failure probability or supersede the original gates.

## Reproduce the checks

From the checkout root with Python 3.11 or later, run `python3 -B artifacts/kh-sprint-2026-12-19/h2/exposure.py`. This checks the [saved reconstruction](schedule.json) against the [current manifest](capture.json), the public trace test IDs and all fixed-clip IDs. It also rebuilds the additional CPU and A100 and expanded A100 [batch hashes](../../qualia-sprint-2026-12/h2/summary.json) from ordered IDs and [archived scores](../../qualia-sprint-2026-12/h2/scores.json.gz). Validation membership comes from replaying the sampling rules and checking the recorded counts. The old validation score summary does not enumerate individual IDs. The check uses the saved 1.5B scalar scores without refitting or rerunning the projections.

To reconstruct the schedules from public text, prepare a private data directory with the [pinned corpora](../../../scripts/capture_hadamard_corpus.py) and `config.json`, `merges.txt`, `tokenizer.json`, `tokenizer_config.json` and `vocab.json` from the [0.5B tokenizer revision](../../../scripts/capture_hadamard_layers.py). The filenames and hashes are in [the script](replay_schedule.py) and [capture manifest](capture.json). Use Python 3.12.3, PyArrow 21.0.0, Transformers 4.57.6, tokenizers 0.22.2 and NumPy 2.5.1. No weights are needed. With `data` and `out` pointing to that directory and a fresh output directory, run

```sh
h=artifacts/kh-sprint-2026-12-19/h2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TOKENIZERS_PARALLELISM=false HF_HUB_OFFLINE=1
python -B "$h/replay_schedule.py" "$data" > "$out/schedule.json"
cmp "$h/schedule.json" "$out/schedule.json"
```

The independent sampler compared the two tokenizer interfaces on every passage before filtering short inputs. It matched the current ordered parent IDs, every model-input digest and the full 61-token window digest. The recomputed additional and expanded content digests match the earlier [protocol](../../qualia-sprint-2026-12/h2/runners/expanded-holdout/protocol.json). The schedule replay used no model inference, activation scores or old tensor archives.
