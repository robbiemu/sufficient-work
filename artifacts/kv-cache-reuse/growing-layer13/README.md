# Selective coded reads through a growing layer-13 cache

Twelve held-out layer-13 histories of BF16 Qwen2.5-1.5B-Instruct each reached 256 generated query positions and crossed two decode seals. The panel uses different PG-19 books and RULER seeds from the earlier layer-13 tests. The RULER cases share their generator and essay haystack. Across 3,072 layer invocations, each selective reader and the complete coded control produced 36,864 per-head output certificates against dense attention on the same captured operands. The primary line bill sums both groups and includes construction, appends, the two seals, refreshes, query scratch and any fallback. [Frozen plan](plan.json) · [Freeze digest](freeze.json) · [Input manifest](manifest.json) · [Output certificate and line accounting](method.md)

## Layer invocation traffic

Values are percentages of the raw BF16 K+V bytes for the same invocation. The paired p95 columns rank the differences on individual invocations, in percentage points. Each nominal context contains two histories per workload. Repeated steps and the groups within one history are correlated. [Full summary with per-group and absolute-byte results](summary.json) · [Per-invocation receipts](calls/)

| Workload and context | Invocations | Static p95 | Shared p95 | Complete coded p95 | Static minus complete, paired p95 | Shared minus complete, paired p95 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19, 16K | 512 | 50.39 | 50.50 | 56.79 | −6.18 | −6.04 |
| PG-19, 24K | 512 | 48.52 | 48.59 | 56.74 | −8.09 | −8.03 |
| PG-19, 32K | 512 | 46.27 | 46.49 | 56.40 | −10.12 | −9.82 |
| PG-19, pooled | 1,536 | 49.24 | 49.26 | 56.75 | −7.32 | −7.34 |
| RULER, 16K | 512 | 46.94 | 47.26 | 56.60 | −9.56 | −9.31 |
| RULER, 24K | 512 | 48.50 | 48.59 | 56.47 | −7.84 | −7.76 |
| RULER, 32K | 512 | 44.94 | 45.07 | 56.39 | −11.42 | −11.26 |
| RULER, pooled | 1,536 | 47.01 | 47.03 | 56.58 | −9.40 | −9.35 |

Both readers passed all six frozen cells and both pooled gates. Both beat the full comparator on 1,534 of 1,536 PG-19 invocations and every RULER invocation. The losses were the cold calls on books 10321 at 16K and 10356 at 24K. On book 10356, the static and shared cold calls used 781,312 and 940,288 more bytes than the complete reader. The earlier 16K holdout also retains its positive paired p95 differences at the group unit. [New summary](summary.json) · [Earlier 64-step holdout](../layer13-holdout/README.md)

The static reader's complete lifetime bills were 73.33–82.29% of the matched complete coded scans. The shared reader used 73.75–82.27%. The static and shared maximum certificates were each 4.898% of original weighted RMS. Their maximum audited errors were 1.097% and 1.289%. The complete reader's maximum certificate was below 4.501%, and its largest audited error was 1.683%. All 6,144 group queries per arm completed without retry or fallback. The static and shared readers left at least one entire coded value tile unopened in 6,078 and 6,076 group queries respectively. On 439 shared calls all six heads assigned more than 10% of ordinary attention mass to the unread value rows. The reader represents their output contributions using paid summaries and reads every key. [Coverage and remaining key discovery](method.md)

## Construction and workspace

The table sums modeled transfers across twelve histories and both groups. Decode seal traffic includes the local appends that trigger the two seals for each group. Warm append traffic covers the remaining local raw append writes. Query reads and scratch are itemized per arm in the receipts. [Summary and complete ledger](summary.json)

| Component, bytes | Static | Shared | Complete |
| --- | ---: | ---: | ---: |
| Initial writer | 484,112,128 | 484,112,128 | 465,106,304 |
| Decode seals and their local appends | 5,471,360 | 5,471,360 | 5,253,120 |
| Warm local appends | 3,108,864 | 3,108,864 | 3,108,864 |
| Initial snapshot publication and staging | 0 | 1,904,640 | 0 |
| Decode-seal snapshot refresh and staging | 0 | 3,836,928 | 0 |
| Compressed residual spool reads and writes | 2,103,600,000 | 2,135,092,352 | 0 |
| Fallback traffic | 0 | 0 | 0 |
| Peak serialized auxiliary footprint per group | 371,968 | 441,344 | 0 |
| Peak persistent representation per group | 10,536,448 | 10,577,792 | 9,503,616 |

The largest replay-worker RSS, including audit arrays and local computation, was 764,575,744 B on the capture host. Since every query saw the original decoder operands, the result concerns the operator and its billed representation over these observed growth trajectories. Device serving latency and quality under approximate autoregressive feedback remain open. [Workspace model](method.md)

A separate reviewer reproduced the phase and byte totals for all histories and independently rebuilt the certificates, physical selected lines, and snapshot replacement at both seals on the fresh 24K RULER seed 74. [Independent review](review/README.md)

## How this answers K

The frozen regime supplies an output certificate for unopened value tiles and lower charged traffic than a complete coded reader. Exact layer-0 reuse provides a zero-error control with a different source of savings. Repeated BF16 projections share exact stored words there, and the writer continues through repeated seals above 2,048 classes. The matched development dispatch combines exact layer-0 reuse and static deeper-layer selection at the same positions, with construction charged at layer 0. [Growing writer and dispatch](../growing-layer0/README.md)

The frozen near-32K layer-0 regional reader closes two-position exact-key records before one group reads their keys. Full exact keys plus selective value reads beat the regional reader using the same value rule on 121 of 122 matched comparisons. On the one win, regional key and routing savings barely cover the extra value reads. The next test is whether construction-time mass summaries can preserve the value decisions while visited headers, exact refinements and refreshes grow sublinearly. [Regional results and failure case](../prototype-regions/README.md)

If every value equals the same vector, returning that vector gives zero output error for any weight distribution. With uniform weights, the ordinary unopened mass still equals the fraction of unopened positions. An output certificate and a 2.5% ordinary missed-mass certificate therefore ask for different information. Li's candidate-generation question additionally concerns the perturbed sample. Both discovery questions remain open. [K3 criterion](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Li, §7](https://arxiv.org/html/2610.24991v1#S7)

## Reproduce

The capture requires the pinned [Qwen checkpoint](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct/tree/989aa7980e4cf806f80c7fef2b1adb7bc71aa306), the PG-19 source objects in the prepared receipt, and the pinned public RULER archives and extracted files. The asset recipe and checkpoint hashes are in the earlier holdout and the manifests. Preparation used Python 3.12.10 and the package versions recorded in the prepared receipt. Capture used MLX 0.32.5 on local Metal. The replay uses Python 3.12.10 and NumPy 2.5.5. [Public asset recipe](../../rekv-engineering/README.md) · [Prepared source and token hashes](prepared.json) · [Capture and tensor hashes](manifest.json)

```sh
packet=artifacts/kv-cache-reuse/growing-layer13
work=/absolute/scratch
python_bin=/absolute/python

rtk proxy "$python_bin" -B "$packet/capture_panel.py" prepare \
  --checkpoint "$CHECKPOINT" --assets "$ASSETS" \
  --books "$PG19_FOURTH" "$PG19_FIFTH" --tokens "$work/tokens"
rtk proxy "$python_bin" -B "$packet/capture_panel.py" capture \
  --checkpoint "$CHECKPOINT" --tokens "$work/tokens" --output "$work/bf16" \
  --manifest "$work/manifest.json"
rtk proxy "$python_bin" -B "$packet/capture_panel.py" audit \
  --tokens "$work/tokens" --output "$work/bf16" --manifest "$work/manifest.json"
rtk proxy "$python_bin" -B "$packet/replay.py" "$work/bf16" "$work/manifest.json" "$work/calls" --jobs 8
rtk proxy python3 -B "$packet/summarize.py" "$work/manifest.json" "$work/calls" "$work/summary.json"
```

To verify the published aggregation from the tracked receipts, run the summarizer with the packet's manifest and calls directory, then compare its output with the tracked summary. Reproducing the replay on regenerated inputs is a separate check. The recorded wall times and worker RSS can vary. The paired bills, bounds, masks, emitted-vector hashes and frozen gates are the comparison fields. [Replay source and checksums](SHA256SUMS)
