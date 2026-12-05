# Integer attention guard on Spark

The packed integer reader uses two bytes per key–value coordinate pair and a shared affine channel scale in each 128-row tile. It quantizes the projected query and nonnegative shifted weights into two signed byte planes. Signed Tensor Core MMA uses exact I32 accumulation within the stated depth and overflow bounds. The additional real-valued operations use explicit floating-point allowances. The [arithmetic proof](proof.md) specifies the host-domain checks and the assumptions on binary32 scaling, PTX exponentiation, summation, and BF16 return.

[Integer MMA specification](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#warp-level-matrix-instructions-mma) · [PTX exponential specification](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#floating-point-instructions-ex2)

## CPU controls and completion

On 224 deeper and expanded groups, an initial-only forecast matched the complete adaptive repair sequence and guard at all checkpoints for the frozen K9/V7 and K10/V6 formats. The improved K10/V6 codec chooses a dyadic or affine channel grid using only its stored key reconstruction residual. This was a post hoc choice. Ordered exact repair with a 32-tile cap accepted all 224, with a maximum of 17 restored tiles and no all-remaining completion. The checked fallback completed all six groups missed by the original affine codec at the 16-tile cap. The improved codec still matched the forecast order.

With the improved codec and a separately repriced lossless exact backing, charged CPU traffic reached 87.31% of the independently packed exact reader at p95 and 98.14% in the worst case. Raw exact restores increased the worst case to 102.16%. A stress model charging repeated loads across CTAs increased p95 to 121.82% and worst-case traffic to 187.94%. The repriced lossless restores have no measured GPU timing. [Checked completion](complete-summary.jsonl.gz) · [Packed restore ledger](packed-summary.jsonl.gz)

## Spark

The first K9/V7 smoke verified 775,680 signed integer score accumulators and the same number of integer value accumulators against the CPU implementation. The separate scan took about 51–54 µs at median CUDA-event time. The full four-attempt launch schedule took about 116 µs. On RULER layer 0, both feedback and the strongest fixed guard restored the same three tiles. A mass-priority control had to use dense fallback at the three-attempt budget. The early-stop measurement charges scalar status transfers and that fallback. [Smoke](rekv-integer-k9-smoke.json.gz) · [Charged host stop](rekv-integer-k9-split-stop.json.gz)

The first packed/raw producer fusion requested 255 registers and reported 622 spills. Splitting the producers recovered the initial guard time. The K10/V6 graph benchmark times the candidate and native Flash SDPA through paired graph replay on the same resident inputs. Setup and append are outside the timed region. [Graph timing and validation](rekv-integer-k10-graph.json.gz)

| Capture | Feedback median wall | Flash median wall | Feedback / Flash paired wall p95 | Feedback / fixed paired wall p95 |
| --- | ---: | ---: | ---: | ---: |
| PG-19 layer 0 | 52.70 µs | 70.70 µs | 0.772 | 1.040 |
| PG-19 layer 27 | 49.12 µs | 78.34 µs | 0.703 | 1.038 |
| RULER layer 0 | 58.41 µs | 68.79 µs | 1.087 | 1.061 |
| RULER layer 27 | 48.68 µs | 73.64 µs | 0.946 | 1.075 |

Feedback and fixed certification made the same repair choices in all four groups. The largest independent normalized error of the graph feedback output was 0.001601. The graph comparisons measure fixed-budget execution. The host-stop experiments exercise the dense fallback and check its output on the captured inputs. A device guarantee for that dense branch would need a certified dense kernel or a separate verifier.

## Reproduction

Use the [four Spark captures](../../../kv-summary-sprint/prepare_spark_inputs.py) and the [validated deeper and expanded panels](../../README.md). From the repository root, set `integer` as shown. The compact affine helpers live in the parent Spark directory.

```sh
integer=artifacts/rekv-solve/spark/integer
export PYTHONPATH="scripts:$integer/.."
python3 -B "$integer/panel_oracle.py" "$deep" deeper
python3 -B "$integer/completion.py" expanded "$expanded" > completion.jsonl
python3 -B "$integer/reprice.py" expanded "$expanded" completion.jsonl
python3 -B "$integer/integer_timing_graph.py" "$inputs" "$out/integer.json" \
  --bits 10 --repairs 1 --host-stop --cuda-graph --repeats 48 --warmup 12 --ptx
```
