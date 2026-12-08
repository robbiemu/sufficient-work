# Shorter fixed prefixes buy fewer key lines on the development trajectory

The 2+1+1 reader buys two bits per coordinate for every sealed key, then fetches the third and fourth planes by row group. A two-byte checkpoint every eight rows locates the lossless rank records. The rank stream and exact words agree with the 3+1 writer. Both physical readers reproduced all 22 adaptive transcripts against the signed selective scan. [Independent review](review.md) · [Split receipt](actual_22.json) · [Signed receipt](signed_actual_22.json)

| Offset | Split K bytes | 3+1 K bytes | Signed K bytes |
| --- | ---: | ---: | ---: |
| 0 | 3,609,984 | 3,993,088 | 4,611,840 |
| 383 | 3,418,240 | 3,837,440 | 4,534,272 |

The 22 matched queries save 23,444,992 B before publication, 20,977,792 B with fused writes and 4,233,472 B when the split writer alone rereads the incoming raw keys. The checkpoints add 16,384 B of final resident capacity and 16,640 B of publication compared with 3+1. The paid p95 falls from 4,752,128 to 3,880,608 B. [Publication and cadence](cadence.json) · [Previous prefix](../progressive-prefix/README.md)

The base pass buys 36 B per sealed row including its share of the header. Directed proposals at the third and fourth plane bought the same lines as the independently computed terminal sets. The actual walk makes more cap checks and the modeled scratch round trip grows from 38.87 and 37.34 MB to 47.15 and 45.99 MB at the endpoints. All byte comparisons assume in-call retention and price distinct persistent lines. The final two endpoints of the Qwen3 RULER 32K layer-13 control lose by 493,952 and 889,088 B. In that capture, the third plane is reached often enough to consume the fixed-prefix saving. [Control receipt](qwen_actual_2.json)

The exact native pivot and the dense nominal calculation agree in the matched captures. The finite BF16 cancellation fixture exhibits a distinct nominal pivot. A generic reader needs explicit completion on this boundary and on grid exhaustion. The 2+1+1 physical replay demonstrates the frozen sparse transcripts. The separate directed sampled-output result uses the 3+1 layout. [Pivot fixture](nominal_boundary.py) · [Directed FP32 issuer](../directed-sampled-output/proof.md)

## Reproduce

Run from the repository root with assertion-enabled Python 3.12.10, NumPy 2.5.5 and one BLAS thread. Set `PACKET` to this directory, `RAW` to the [authenticated raw capture root](../../rolling-generalization/capture/README.md#stage-a-verified-recapture), `OUT` to a writable scratch directory and `PYTHON` to the pinned interpreter. The output and capture paths can be supplied with `K_SPLIT_OUT` and `K_SPLIT_RAW`. The archived original `paid.json` and `cadence.json` identify the frozen source hashes. The portable source changes these path bindings, so its regenerated receipts have different source-hash fields.

~~~sh
export K_SPLIT_RAW="$RAW" K_SPLIT_OUT="$OUT"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy "$PYTHON" -B "$PACKET/screen.py"
rtk proxy "$PYTHON" -B "$PACKET/paid.py"
rtk proxy "$PYTHON" -B "$PACKET/cadence.py"
rtk proxy "$PYTHON" -B "$PACKET/run_panel.py"
rtk proxy "$PYTHON" -B "$PACKET/signed_panel.py"
rtk proxy "$PYTHON" -B "$PACKET/line_unions.py"
rtk proxy "$PYTHON" -B "$PACKET/qwen_control.py"
rtk proxy "$PYTHON" -B "$PACKET/publication.py"
rtk proxy "$PYTHON" -B "$PACKET/synthetic.py"
rtk proxy "$PYTHON" -B "$PACKET/nominal_boundary.py"
rtk proxy cmp "$OUT/actual_22.json" "$PACKET/actual_22.json"
rtk proxy cmp "$OUT/signed_actual_22.json" "$PACKET/signed_actual_22.json"
rtk proxy cmp "$OUT/qwen_actual_2.json" "$PACKET/qwen_actual_2.json"
~~~
