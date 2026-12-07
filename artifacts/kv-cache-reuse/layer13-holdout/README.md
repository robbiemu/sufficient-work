# A frozen layer-13 test on twelve new greedy histories

## Design

The earlier six greedy histories suggested a layer-specific effect. On layer 13 the p95 shared-reader and full-coded bills were 54.51% and 56.69% of raw BF16 K+V for PG-19, and 55.98% and 56.67% for RULER. The p95 of the paired difference was −2.14 and −0.49 percentage points, with 65/66 and 64/66 wins. Layer 27 reversed the tail result, with paired p95 differences of +10.75 and +4.24 points. The shared-reader p95 also exceeded the full-coded p95 on both workloads in layer 0. The retrospective breakdown comes directly from the archived call receipts. [Development receipts](../coded-projection-deflate.json.gz)

We fixed layer, policy, comparator, input families, query offsets, error checks and criteria before capturing any new history. The plan digest was recorded with the coordinating investigator before capture. We used two distinct PG-19 test books and two distinct RULER seeds at each native 16K, 24K and 32K context. All twelve families are disjoint from the six development histories. Ten source token streams were already pinned at the target context. The seventh-panel book 29973 uses its 24K prefix and the pinned generator independently instantiates seed 37 at 24K. RULER cases share the generator and essay collection. [Frozen plan](plan.json) · [Source IDs, token digests and versions](prepared.json)

Every measured group receives all the same post-RoPE keys and recent raw V rows in both arms. The candidate seals V rows to at most 2% relative error and publishes a single feature from the first query's paid rows. Its signed 16-bit residuals use the frozen tail-priority histogram, lossless per-tile deflate and selective spool reads. The comparator reads the complete 4.5%-budget value stream. Both include the raw local pair. A 128-byte cold line is the access unit and the denominator is 512 bytes per row, for one group of six query heads. The error metric is output Euclidean error divided by the exact attention-weighted value RMS on original BF16 operands. For row-relative budget η and coded-value projection bound e, the combined error is at most η + (1+η)e. Each returned vector has its own directed-arithmetic bound and a separate binary64 dense audit. [Prior certificate and example](../projection/moment-scope.md) · [Frozen hybrid](../coded_projection.py) · [Physical full comparator](../projection/coded_value_stream.py)

Each history consumes up to 64 greedy argmax tokens from the pinned BF16 Qwen decoder. Offset zero pays the snapshot write and feature staging. Both KV groups contribute at offsets 0, 1, 3, 7, 15, 23, 31, 39, 47, 55 and 63 when reached. Within each workload the prespecified traffic criteria require a lower marginal nearest-rank p95, a strictly negative nearest-rank p95 of paired candidate-minus-control differences, and strictly lower bytes on a majority of calls. The two p95s answer different questions because their order statistics may select different calls. Each source must reach offset 15. An unpriced failed pass or a failed certificate invalidates its comparison. Repeated offsets and groups from one history are correlated. [Plan](plan.json)

## Held-out traffic

The frozen shared reader passes all three criteria in each workload when the three context lengths are pooled with equal numbers of histories. Each workload contributes 132 calls from six histories. All histories reached 64 greedy positions, both groups produced their snapshots, and all 264 primary calls used their ordinary path. The largest combined error certificate on the 1,584 head outputs was 4.898% of original-value RMS. The largest numerical error was 1.038%. For the full-coded control these maxima were below 4.501% and 1.256%. The replay independently checked the cold physical K and V counts for every comparator call. [Paired call receipts](calls.json.gz) · [Summary](summary.json)

| Workload and nominal context | Calls | Shared p95 (% of BF16 K+V) | Full-coded p95 (%) | Paired p95 difference (pp) | Shared wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19, all | 132 | 55.17 | 56.80 | −1.51 | 129 |
| RULER, all | 132 | 56.19 | 56.67 | −0.38 | 127 |
| PG-19, 16K | 44 | 57.40 | 56.84 | +0.74 | 41 |
| RULER, 16K | 44 | 56.88 | 56.68 | +0.35 | 40 |
| PG-19, 24K | 44 | 55.49 | 56.71 | −1.22 | 44 |
| RULER, 24K | 44 | 54.71 | 56.67 | −1.85 | 44 |
| PG-19, 32K | 44 | 49.37 | 56.80 | −7.24 | 44 |
| RULER, 32K | 44 | 55.32 | 56.56 | −1.17 | 43 |

At the paired PG-19 median, on book 29973, group 0, offset 1, both readers paid 4,448,128 key bytes. The candidate opened 2,300 of 24,448 sealed V rows. Its value reads fell from 2,639,232 to 445,312 bytes. Summaries, snapshot and scratch added 695,936 bytes, leaving 1,497,984 bytes of savings. The largest PG-19 loss occurred on book 6412, group 0, offset 39. Opening 11,394 of 16,256 rows at the tighter coding budget saved only 1,024 value bytes. The other charges added 528,128 bytes, giving a 527,104-byte loss. Both results passed their error checks. [Per-call bills and masks](calls.json.gz)

The one-time sealed representation also has a cost. Across the twelve KV groups in each workload, the candidate's complete coded V stream and static certificate fields occupied an additional 9,512,576 PG-19 bytes and 9,526,528 RULER bytes relative to the full-coded comparator. These are the extra persistent bytes to publish once. Query bills already include the separate historical snapshot writes and working spool traffic. Summed query savings across the eleven measured offsets were 183,675,776 and 149,097,984 bytes respectively. Seal computation, its temporary memory traffic and hardware latency remain unmeasured. Both readers scan all keys. [Seal and query accounting](summary.json)

## What the historical feature adds

A secondary control uses the same 2% V code, static summaries, histogram and compressed spool, and removes the first-query feature. The frozen replay already scored this arm on every warm call. A separate pass executed all 24 cold calls with publication disabled. All 24 selected-mask and emitted-vector digests matched the measured cold decisions. Their bills decreased by the snapshot write and feature staging. [Cold replay](static_control.py) · [Control receipt](static-control.json)

| Workload | Static-only p95 (% of BF16 K+V) | Static minus full, paired p95 (pp) | Static wins over full | Shared minus static, paired p95 (pp) | Shared wins over static |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 | 53.97 | −2.61 | 130/132 | +1.19 | 36/132 |
| RULER | 55.66 | −0.82 | 127/132 | +1.15 | 61/132 |

The static reader uses fewer bytes at pooled group p95 in both workloads. In an exploratory comparison, we also paired the two KV groups at each history and query offset. We summed each arm's byte bills and both groups' dense BF16 denominators before taking nearest-rank p95. Percentages below are shares of dense BF16 K+V for the stated unit. [Per-call bills](calls.json.gz) · [Static control](static-control.json)

| Workload | Read unit | Observations | Shared p95 | Static p95 | Full-coded p95 |
| --- | --- | ---: | ---: | ---: | ---: |
| PG-19 | KV group | 132 | 55.17% | 53.97% | 56.80% |
| PG-19 | Layer invocation | 66 | 50.03% | 49.92% | 56.53% |
| RULER | KV group | 132 | 56.19% | 55.66% | 56.67% |
| RULER | Layer invocation | 66 | 51.18% | 51.66% | 56.55% |

On RULER the historical feature yields the lower marginal p95 when the billing unit is a layer invocation. The pooled group comparison is the prespecified unit. The regrouping uses the same captured queries and query-side charges. A deployment comparison would freeze its billing unit before capture and measure construction and execution costs. [Regrouping script](compare_aggregation.py) · [Frozen protocol](plan.json)

## Reproduction

From the project root, the summary takes only Python's standard library and the tracked receipts.

```sh
packet=artifacts/kv-cache-reuse/layer13-holdout
python3 "$packet/summarize.py" "$packet/manifest.json" "$packet/calls.json.gz" /tmp/layer13-summary.json
cmp "$packet/summary.json" /tmp/layer13-summary.json
rtk proxy python3 -B "$packet/compare_aggregation.py" "$packet/calls.json.gz" "$packet/static-control.json"
```

A CPU replay needs the BF16 captures and Python 3.12 with NumPy 2.5.5. The replay rebuilds the exact hybrid engine with `patch`, checks its hash against the development receipt and uses the same four-bit through raw value codec and lossless key format. The independent checks serialize and decode both value representations and each exact key tile, read the control from its physical cache, reconstruct the scratch records and sparse-line bill, and audit every emitted primary output against the original BF16 operands. The temporary hybrid, packed streams and scratch files stay outside the checkout. Four workers evaluate distinct source histories.

```sh
"$REPLAY_PYTHON" -B "$packet/replay.py" "$BF16" "$packet/manifest.json" /tmp/layer13-calls.json.gz --jobs 4
"$REPLAY_PYTHON" -B "$packet/summarize.py" "$packet/manifest.json" /tmp/layer13-calls.json.gz /tmp/layer13-summary.json
"$REPLAY_PYTHON" -B "$packet/static_control.py" "$BF16" "$packet/manifest.json" /tmp/layer13-calls.json.gz /tmp/layer13-static.json
```

To regenerate the inputs, use the checked-out source at the plan's policy revision plus this directory. The reference decoder and input helpers at that revision match the earlier b8cfa9896a969b7dba3adb365ce7827de0de1aee reference. Use the checkpoint identified in the plan, the three RULER archives and their extracted files in `ASSETS`, and the six UTF-8 PG-19 objects listed in the prepared receipt in one or more `BOOKS` directories. The 16K sources include the teacher archive's four local query positions. The decoder itself takes at most nominal context minus 64 source tokens, including when preparing the new greedy histories. All original source and known token digests are verified. The preparation environment versions are in the prepared receipt. The capture environment requires MLX 0.32.5 on Metal, NumPy 2.5.5 and Tokenizers 0.23.3. Use an empty scratch directory for `TOKENS` and `BF16`. [Public source asset recipe](../../rekv-engineering/README.md) · [Checkpoint file hashes](manifest.json)

```sh
"$PREP_PYTHON" -B "$packet/capture.py" prepare --checkpoint "$CHECKPOINT" --assets "$ASSETS" --books "$BOOKS" --tokens "$TOKENS"
cmp "$TOKENS/prepared.json" "$packet/prepared.json"
"$CAPTURE_PYTHON" -B "$packet/capture.py" capture --checkpoint "$CHECKPOINT" --tokens "$TOKENS" --output "$BF16" --manifest "$WORK/manifest.json"
"$CAPTURE_PYTHON" -B "$packet/capture.py" audit --tokens "$TOKENS" --output "$BF16" --manifest "$packet/manifest.json"
```

The audit reconstructs the source prefix plus the generated IDs, checks each NPZ, its query positions, dtype and shape, and checks separate Q/K/V word digests. The manifest names the capture device and software. The frozen greedy wrapper must also match an independent cached decoder on the short token fixture. Large tensor files are regenerated locally. [Capture helper](capture.py) · [Replay and audit](replay.py)
