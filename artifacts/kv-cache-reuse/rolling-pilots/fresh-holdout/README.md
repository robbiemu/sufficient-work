# Frozen key layouts on a disjoint 64K PG-19 window

The new SmolLM3-3B capture starts from a disjoint token window of the same PG-19 test book as development. It uses the pinned native BF16 operands, 65,088 prefill tokens and 384 exact greedy steps. The reader configurations and selection of layers and groups were fixed before inspecting this capture. The shared book makes this a held-out trajectory within one workload. [Frozen plan](fresh_holdout.md) · [Source and model pins](capture/input.json) · [Capture manifest](capture/capture-manifest.json)

The broad survey contains 198 group calls and three candidate layouts. On the 72 group-0 endpoints across all 36 layers, the split and progressive layouts each win 31 calls against signed, with both endpoint wins in 15 layers. Across those 72 calls the split layout saves 0.266% in aggregate key reads and 3+1 uses 2.430% more. On all 198 calls the split wins 74 and 3+1 wins 73 against signed. Split total key reads are 5.335% higher. The signed comparison uses the same exact sampled V policy. [Broad receipts](fresh-transfer/) · [Independent review](review/review.md)

On the predeclared layer-17 slice, both ranked layouts beat signed selective and the PR #16 rolling reader on all 44 scheduled calls, across KV groups 0 and 3. The authenticated query operands match across arms. A physical split replay reproduced all terminal key charges on the 44 calls. The reviewer also reran the physical signed reader at the first and last offset of each group and reproduced its charges. Values gathered by the sampled readers differ from the directed rolling reader's retained codec policy. [Layer-17 pairings](fresh-rolling/) · [Physical signed checks](review/signed-endpoints.json)

| KV group | Signed query B | Progressive 3+1 query B | Split 2+1+1 query B | PR #16 rolling query B |
| --- | ---: | ---: | ---: | ---: |
| 0 | 103,183,104 | 89,194,752 | 79,974,784 | 359,202,176 |
| 3 | 109,122,432 | 96,979,712 | 89,374,592 | 358,268,544 |

With fused cache publication and all append operations across the trajectory, total lifecycle and query bytes are 267,752,320 for signed, 246,581,888 for 3+1 and 229,790,080 for split. The PR #16 rolling reader's standalone publication and query traffic totals 821,692,032 B. With candidate-only raw-key rereads and directory read charges, the 3+1 win turns into a 12,317,696 B loss against signed, while split retains a 4,473,600 B win. Split's arithmetic and read evidence use the nominal stopping estimator. [Lifecycle and reaccess assumptions](review/review.md#lifecycle-and-working-state)

## Emitted-word checks

The directed **3+1** query ran on all 44 target calls. It bought its adaptive observations and returned 176 FP32 head outputs at the 5% original weighted RMS gate. Its stops, first entries, heavy sets, sampled union, K and V read totals, and fine and rank line IDs matched the terminal ledgers. The program checked each returned word vector as issued. The largest recorded outward ratio was 4.982%. The ideal probability budget is 5% false issuance per head per fixed query, with 20% as the union bound for a four-head call. The receipts confirm the delivered decisions on one discrete addressed tape per call. [Group 0 word receipt](fresh-fp32-g0.json) · [Group 3 word receipt](fresh-fp32-g3.json) · [Probability and oracle contract](../directed-sampled-output/proof.md)

The layouts buy a compact prefix for every sealed key. The slice shows a gain in matched native reads in this model, layer, and trajectory. The broad transfer results leave the proposed across-most-layers win open.

## Reproduce

From the repository root, set `PACKET` to this directory, `PREVIOUS` to the authenticated original PR #16 capture root (with `inputs` and `models`), `FRESH` to a new scratch directory, and `OUT` to a different writable scratch directory. Use the pinned versions of Python, NumPy, MLX and tokenizers and the original [native capture instructions](../../rolling-generalization/capture/README.md). Repeat the input checks and compare the canonical operand hashes in the generated manifest. Record separate capture timing and memory observations on a new run. Set `PROG` to `../progressive-prefix`, `SPLIT` to `../split-prefix`, and `ISSUER` to `../directed-sampled-output`, each resolved from `PACKET`.

~~~sh
rtk proxy "$PYTHON" -B "$PACKET/prepare_fresh.py" "$PREVIOUS" "$FRESH" "$PACKET/fresh_holdout.md"
rtk proxy "$PYTHON" -B artifacts/kv-cache-reuse/rolling-generalization/capture/capture_native.py "$FRESH" smollm3/pg19-65536-later
export PYTHONPATH="$PROG:$PWD/artifacts/kv-cache-reuse/rolling-generalization"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PYTHON" -B "$PACKET/fresh_transfer.py" "$FRESH" "$PROG/row_reader.py" "$PROG/cadence.py" "$SPLIT/screen.py" "$OUT/broad" --jobs 3
rtk proxy "$PYTHON" -B "$PACKET/fresh_transfer.py" "$FRESH" "$PROG/row_reader.py" "$PROG/cadence.py" "$SPLIT/screen.py" "$OUT/rolling" --layers 17 --rolling
rtk proxy "$PYTHON" -B "$PACKET/fresh_fp32.py" "$FRESH" "$PROG/row_reader.py" "$ISSUER" "$OUT/rolling" "$OUT/fresh-fp32-g0.json" 0
rtk proxy "$PYTHON" -B "$PACKET/fresh_fp32.py" "$FRESH" "$PROG/row_reader.py" "$ISSUER" "$OUT/rolling" "$OUT/fresh-fp32-g3.json" 3
~~~
