# Frozen compact residual certificate on the code panel

Both compact variants transfer to the existing CPython capture. They beat matched no-mark caps, the prior 32-bin no-mark certificate and the frozen packed eager reader on all twelve calls under each separate target. The quadratic variant wins against all tested controls on five ordinary-mass calls and four original-RMS calls. Strengthened lossless full K remains cheaper in the sum across all twelve calls. [Frozen transfer design](design.md) · [Method and development](../small-scratch/README.md) · [Proof](../small-scratch/proof.md) · [Independent audit](../review/small-scratch/review.md)

## Selection and execution

The source policy and Alice primary evidence were sealed before the first compact code-panel execution. The author was restricted to Alice. Root already knew the earlier 32-bin method's code-panel outcomes, and this is explicitly a transfer to an existing input rather than a newly untouched dataset. The code source itself and its native tensors were selected and produced before compact-bound development. All three layers, four positions, two heads, three arms and both criteria were retained without tuning. [Start record](execution-start.json) · [Completion record](execution-complete.json) · [Exact result identities](RESULTS-SHA256SUMS)

The capture is the independently reproduced Qwen3-0.6B CPU BF16 history from CPython v3.12.0. The prefixes have 4,097, 4,098, 16,385 and 16,386 keys; the two native query heads share KV group zero. The twenty-four head observations are correlated. Ordinary omission at most 1/40 and output error at most 5% of original softmax-weighted value RMS are separate cold requests with their own stopping and V acquisition. [Capture provenance and replay](../review/code-capture/review.md)

## All-call comparisons

| Strict wins out of twelve two-head calls | Chord ordinary | Chord RMS | Quadratic ordinary | Quadratic RMS |
| --- | ---: | ---: | ---: | ---: |
| Matched no-mark per-key caps | 12 | 12 | 12 | 12 |
| Previous 32-bin no-mark certificate | 12 | 12 | 12 | 12 |
| Frozen packed eager four-bit reader | 12 | 12 | 12 | 12 |
| Raw full K with selected V | 9 | 9 | 10 | 9 |
| Strengthened lossless full K with selected V | 5 | 4 | 5 | 4 |
| Every listed control, including all four historical cap policies | 5 | 4 | 5 | 4 |

| Sum of twelve complete cold calls, bytes | Ordinary mass | Original weighted RMS |
| --- | ---: | ---: |
| Matched no-mark caps | 32,126,464 | 35,392,000 |
| Previous 32-bin no-mark reader | 29,562,368 | 32,688,384 |
| Chord | 28,344,064 | 31,432,960 |
| Quadratic | 27,733,504 | 30,720,000 |
| Strengthened lossless full K plus selected V | 26,277,376 | 27,259,392 |

The strengthened full-key control is the previously frozen minimum of seven actual reversible layouts compressed with zlib, with self-describing aligned headers. Its stronger compression changes only the K frame; the exact full-score issuer's selected V and optional norm reads stay fixed. The reference's construction work, stored frames and byte inversion were independently checked. [Whole-key control](../review/root-aggregate-controls/README.md) · [Independent C replay](../review/key-codecs/review.md)

The quadratic reader saves 4,392,960 ordinary and 4,672,000 RMS source/index bytes against matched caps across the panel. Relative to the strengthened full-key control it spends 1,456,128 more ordinary bytes and 3,460,608 more RMS bytes. Retaining those losses prevents a per-call subset from becoming an average-performance claim. The full per-call comparison includes all old cap variants and the prior 32-bin method. [Checked summary](summary.json)

At layer 27 and length 16,385, quadratic ordinary buys 514 original K rows and 501 V rows. The full bill is 1,353,344 B, including the paid index and spectral summary, versus 1,788,672 B for matched caps and 2,967,424 B for strengthened full K. Quadratic RMS buys 1,606 K and 1,597 V and costs 1,945,984 B, versus 2,618,880 B and 3,040,128 B respectively. These are distinct source/index-line bills. The common 512-byte query and 1,024-byte answer can be added equally. [Layer-27 original-word receipts](results/receipt-27.json)

All ordinary heads certify their target. At the separate quadratic RMS stop, 23 of 24 heads also satisfy the ordinary 1/40 inequality; ordinary omission is not the RMS contract. The independent 224-bit replay encloses the maximum quadratic output error at 0.01042945 of original RMS, below the 0.05 target. It reconstructs active block bounds after every affected row deletion rather than trusting the subject's incremental sums. [Independent audit](../review/small-scratch/review.md)

## Capacity, traffic and construction

The compact record occupies 17 bytes per sealed row and head, plus packed block state and running totals. At the illustrative layer-27 long call the ordinary certificate's additional named capacity ceiling is 634,562 B and the RMS ceiling is 659,982 B. The previous two-head gain table alone required 8,843,264 B. These figures exclude substantial common index, score, ordering, V staging and interpreter storage; they are not whole-process memory figures.

The ordinary example makes 13,574,514 additional logical data-array byte accesses, including setup and rereads of shared inputs. RMS makes 15,659,116. These counters describe explicit payload movement under the declared storage model. They do not measure cache misses, physical DRAM transactions or latency. If all new materialized-array accesses are charged to backing while common working buffers remain local, both compact variants lose to matched caps on all twelve calls under both targets. The Alice study separately preserves complete-query allocation profiles, marshalling and deliberately all-spilled sensitivities. [Development memory account](../small-scratch/README.md#query-scratch-and-traffic)

The writer is byte-identical to the earlier spectral writer on these prefixes. Its two-requested-pool schedule charges the 31-block and 127-block packed snapshots, source refetches, summary publication and optional RMS norm construction. Adding that bill to all four observed queries at each layer makes every compact arm lose to raw full K plus selective V. The every-seal schedule is also retained and is more expensive. Common original K/V ingress is outside both sides equally. These four-call workloads do not settle a longer consecutive-decode workload. [Per-layer and per-schedule totals](summary.json) · [Independently reconstructed writer](../review/aggregate-mass/code-writer.json)

The packed integer fields and positive-gap exponent table have explicit numeric guards. Valid finite BF16 inputs can exceed the proxy table's 64-bit gap capacity and stop before issuing a certificate. All archived calls stay in range. The implemented query still scans the complete fine index and every setup proxy. No general BF16-kernel success, sublinear work, device bandwidth, energy or latency improvement is claimed.

## Reproduction

From the checkout root, use Python, NumPy and a C99 compiler named `cc`. The generic runner builds its fused code projection in a temporary directory. Keep assertions enabled. Output paths below are temporary and can be changed.

```sh
study=artifacts/kv-cache-reuse/li-k-search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for layer in 0 13 27; do
  python3 -B "$study/small-scratch/screen.py" \
    --capture "$study/aggregate-native/capture" \
    --manifest-sha256 41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0 \
    --baseline-dir "$study/aggregate-native/results/baselines" \
    --layer "$layer" --output-dir /tmp/compact-code-replay
done
for label in 00 13 27; do
  cmp "$study/small-scratch-native/results/receipt-$label.json" "/tmp/compact-code-replay/receipt-$label.json"
done
python3 -B "$study/small-scratch-native/tabulate.py" > /tmp/compact-code-summary.json
cmp "$study/small-scratch-native/summary.json" /tmp/compact-code-summary.json
```

The root tabulator uses only the standard library. It authenticates the result and stronger-key manifests, rechecks serialized gate inequalities and FP32 word hashes, sums charged sources and reconstructs comparisons and construction totals. Its role is to verify the published ledger. The separate original-word reviewer checks the certificate, decisions and error bounds independently.
