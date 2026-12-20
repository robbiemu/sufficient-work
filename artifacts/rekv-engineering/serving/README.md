# Growing-cache decode on Spark

For the [paired warm GQA layer test](../../../drafts/rekv-warm-gqa.note.md#which-driver-to-run), use [`checked_gqa.py`](checked_gqa.py) for both benchmarks and `--audit`. It checks the FP32 decision words before unpacking. [`paired_gqa.py`](paired_gqa.py) is the frozen source for the original measurements.

The live reader reserves BF16 backing and compact storage. Each decode step
appends the current key and value on the device and checks the returned
attention vector. A whole 128-row tile can be compressed once all its rows
are visible. The initial scan reads a waiting tile in BF16. After
promotion the original BF16 rows remain available for repair. The
CUDA graph uses a device cursor to mask the cache at the
current length and to reject out-of-order appends. [Growing reader](growing.py) · [Promotion arithmetic](promotion-contract.md)

Both promotion schedules use the tighter GPU seal with integer Gram steps.
Immediate promotion completes every group due at a tile boundary. Staggered
promotion assigns each group a fixed delay from zero to 127 rows. This
retains at most 254 exact suffix rows per group and spreads the same number
of promotions across a 128-token interval. The Frobenius and frozen-prefix
variants test cheaper geometry and deferring all new promotions.

## Measurement boundary

The replay loads the pinned BF16 Qwen2.5-1.5B-Instruct checkpoint and runs
the actual model through all 28 decoder layers. Each arm starts from the
same Flash prefill of the same prompt tokens. At decode it maintains its own
past keys and values, including those produced by previous approximate
steps. The attention callback replaces only the decode attention operation.
The main comparisons feed the same next token to every arm. The greedy
comparison feeds back each arm's own argmax, with a fixed step count.
[Driver](decode.py) · [Pinned protocol](protocol.json)

Timed steps include input staging, layer projections and rotary position
encoding, the KV write, any promotion, attention and completion, the
feed-forward layers, logits, argmax, and reduction of the compact reader's
per-head certificate. Host wall time waits for the step to finish. The
instrumentation then collects timings and output diagnostics. Prompt prefill,
cache setup, and graph capture have separate timings. Each arm then
consumes eight warmup rows and runs its measured continuation in one
block. The runner reverses arm order on alternating cohorts. The replay treats
each prompt or prompt cohort as a case. Successive token steps within a
case share weights and cache history.

Raw split-K and lossless packed split-K use the same graph and batch
structure as the compact reader. The packed control verifies that it
reconstructs every BF16 prefill word. It keeps the growing suffix in BF16,
including completed suffix tiles. For a 256-token run this adds at most
319 raw rows including warmup and the initial partial record. The eager comparison
also tests forced PyTorch Flash with a preallocated BF16 cache.
[Lossless graph control](lossless_control.py)

The layer-selective development policy uses staggered compact attention
on the 27 layers that were at least 5% and 2 microseconds faster than both
controls on the two-request development profile. It keeps raw split-K at
layer 8. The compact certificate covers every switched head on its actual
operands. The end-to-end replay reports token agreement and teacher-forced
loss changes as descriptive results.

## Two requests near 32K

The three primary cohorts each pair a PG-19 book with a single-task
RULER prompt. Each runs 256 consecutive measured steps, with visible
lengths 31,616 through 31,871. The sources were used in the earlier
attention panel. The whole-decoder development profile and selection
used the separate sixth panel. Each row below is a prompt cohort.

| PG-19 book and RULER seed | Raw split-K | Lossless packed | Immediate | Staggered | Layer-selective |
| --- | ---: | ---: | ---: | ---: | ---: |
| 29973 and 37 | 5.976 | 5.927 | 5.610 | 5.633 | 5.661 |
| 30312 and 38 | 6.014 | 5.911 | 5.783 | 5.774 | 5.736 |
| 30752 and 39 | 6.062 | 6.006 | 5.776 | 5.634 | 5.660 |

The table gives total synchronized seconds over the 256 decoder steps.
Across all three cohorts immediate promotion reduces the sum of the
256 step times by 2.2–5.4% against lossless packed and 3.8–6.1% against
raw split-K. The staggered ranges are 2.3–6.2% and 4.0–7.1%. The
layer-selective arm has the best total of the compact schedules in
one cohort. Often it saves dense completions, and omitting the layer
does not give a uniform latency gain.

The closest pair in the primary comparison also wins on an
opposite-order repeat. Immediate and staggered compact take 3.9%
and 3.6% less total time than lossless packed on that repeat.
The rerun shares prompts and adds a check on arm order.
[Reverse-order receipt](results/order-sensitivity.jsonl.gz)

The six global boundary steps take 21.81–23.75 ms with immediate
promotion and 21.37–23.22 ms with staggered promotion. The latter is
faster on five of those six steps. Both methods promote 224 group
tiles per cohort. Immediate promotion schedules 112 at each of two
steps, and the staggered schedule promotes one group at a time on
224 different steps. These are schedules within decoder steps. The
layers themselves execute in order. Boundaries and checked completions
are listed in cohort order.

| PG-19 and RULER | Immediate boundary steps (ms) | Staggered boundary steps (ms) | Checked completions (immediate / staggered / layer-selective) |
| --- | --- | --- | --- |
| 29973 and 37 | 23.246, 21.807 | 22.971, 21.371 | 816 / 765 / 606 |
| 30312 and 38 | 23.271, 22.818 | 22.883, 23.215 | 1,334 / 1,268 / 1,048 |
| 30752 and 39 | 23.207, 23.749 | 22.140, 22.907 | 1,122 / 1,040 / 854 |

The staggered reader checks 516,096 head returns in the primary
comparison. It uses checked dense completion for 3,073 of them and
every head passes the 5% cap. It agrees with the lossless packed
arm's argmax on 1,506 of 1,536 teacher-forced predictions and raises
mean next-token loss by 0.00260 nats. The two dense controls already
differ on 31 argmax predictions. Each arm has its own residual stream
and KV trajectory, so the pressure result is a guarantee about
attention on the inputs it actually receives.

At capacity 31,871, the two-request compact arm reserves 2.585 GiB
for its KV backing, packed planes, headers, and geometry. Raw KV
backing takes 1.702 GiB. The measured incremental allocations
including scratch were 2.884–2.896 GiB for immediate compact,
1.785 GiB for raw, and 1.467–1.472 GiB for lossless packed. Model
weights, the common prefill state and roughly 0.032 GiB additional
graph allocations per arm are separate. Common prefill takes
5.92–7.01 s. Initialization takes 18–32 ms for raw and 56–57 ms
for staggered. This lossless implementation spends 13.5–13.9 s
packing the prefill on the CPU and checking every decoded word.
Some setup times include first-use compilation. In the first cohort,
immediate graph setup takes 2.355 s and raw graph setup takes 0.408 s.
That difference alone exceeds the 0.367 s saved during its timed decode.

## Batch, context, and execution controls

- Each compact schedule beats both split-K graph controls on four of the six
  single-request traces. At four requests, an exploratory cohort formed
  from two of the near-32K pairs takes 7.06 s for immediate compact,
  8.06 s for lossless packed and 8.23 s for raw split-K over 256 steps.
  That is 145.1, 127.0 and 124.4 decoded tokens per synchronized second
  respectively. Staggered compact takes 7.14 s and schedules at most
  two group promotions per decoder step.
- At about 8K, staggered compact takes 2.5–5.9% more total time than
  raw split-K in two two-request cases, and 1.5–2.7% more than packed
  split-K. Immediate compact also loses to both controls in both cases.
- On the same two cohorts at about 16K, staggered is within 0.4% of
  lossless packed. It is 1.5% slower than raw on one cohort and 0.3%
  faster on the other. At about 24K, it is 2.1–2.8% faster than packed
  and 4.0–4.8% faster than raw. These exploratory comparisons use
  the same decoder implementation with graphs captured at each capacity.
  [16K receipt](results/length-16k.jsonl.gz) · [24K receipt](results/length-24k.jsonl.gz)
- The matched near-32K eager replay uses 3.44 s for staggered compact,
  3.61 s for raw split-K and 3.31 s for forced PyTorch Flash over 128
  steps. It measures a different execution mode from the graph tests.
- In a separate CUDA graph comparison on the 30312/38 near-32K pair,
  staggered compact takes 8.6% less total time than vLLM's
  FlashAttention-2 kernel. The control uses BF16 and a device sequence
  length with an identity block table over a fixed allocation. The
  two medians are 22.51 and 24.65 ms per step. The graph check spans a
  256-row page boundary with poisoned future rows, verifies where the
  writes land, and compares outputs with sliced native Flash for the
  actual visible lengths. In the repeated four-request cohort,
  staggered takes 15.8% less total time against the same Flash
  control, with medians of 27.51 and 32.55 ms. The comparisons use the
  kernel in the same Qwen driver. [FlashAttention-2 driver](flash_graph.py) · [Two-request receipt](results/flash-graph-paired.jsonl.gz) · [Four-request receipt](results/flash-graph-four.jsonl.gz) · [vLLM attention interface](https://github.com/vllm-project/vllm/blob/main/vllm/vllm_flash_attn/flash_attn_interface.py)
- In the two fixed-length greedy cohorts, staggered compact beats raw
  by 5.4–5.9% and lossless packed by 2.4–3.6%. It agrees with packed on
  358 of 512 generated token positions, and the two dense controls
  agree on 403. These rollouts can diverge after the first different
  argmax.

Across all six frozen jobs, the receipts contain 13,184 timed
decoder steps and 3,852,288 certified compact head instances.
Checked dense completion serves 21,254 of those instances. These
are repeated operations on the recorded prompt cohorts.

The directed natural audit checks 576 returns at layers 0, 8, 13
and 27 on the two development prompts. It samples before, on and
after the applicable promotion row for each group in both schedules.
The observed upper bound on normalized error is at most 0.711%
and every result is within its issued pressure. Four checked heads
use the dense backup. [Audit receipt](results/audit-decoder.jsonl.gz)

## Reusing a request slot

The turnover diagnostic uses two preallocated slots and one graph per
arm. Slot 0 stays near 32K. Slot 1 starts near 32K, is replaced by an
8K request, and then gives way to a new near-32K request. The graph
reads the two current lengths from the device on every launch. Each
replacement pauses both slots for prefill and installation. Each of
the two runs uses 128 timed steps per phase and reverses arm order
on the second run. [Turnover driver](turnover.py) · [Receipt](results/turnover.jsonl.gz)

| Phase | Staggered decode time saved against raw split-K | Raw install | Compact install |
| --- | ---: | ---: | ---: |
| Both long, initial allocation | 6.8–8.0% | 18–32 ms | 58–731 ms |
| Long and new short request | 2.8–3.2% | 2.9–3.3 ms | 9.8–10.0 ms |
| Retained long and new long request | 6.4–6.9% | 8.7–9.2 ms | 28.8 ms |

The initial allocation includes first-use compilation. Short admission
pauses the two slots for about 0.56 s and long admission for about 2.99 s
with compact. Each arm's logits agree word for word with its own fresh
slot reference, including warmup. The reported decode savings exclude
admission and capture. The admission timers include prefill and install.
Across all three phases, adding the two replacement admissions to the
timed steps leaves a 3.5–4.3% reduction against raw, excluding the first
admission and capture.

## Reproduce

Run on CUDA with PyTorch 2.13.0+cu130, Triton 3.7.1 and Transformers 5.19.0.
Use the pinned checkpoint and the same capture directories prepared in
the [attention panel](../README.md). The serving replay uses the public
token sequences from those captures and computes new CUDA model states.

```sh
serving=artifacts/rekv-engineering/serving
rtk proxy "$cuda_python" -B "$serving/run_panel.py" "$checkpoint" "$seventh" "$output"
rtk proxy "$cuda_python" -B "$serving/bench_promotion.py" "$sixth" > "$output/promotion.jsonl"
rtk proxy "$cuda_python" -B "$serving/check_promotion.py"
rtk proxy "$cuda_python" -B "$serving/check_growing.py"
rtk proxy "$cuda_python" -B "$serving/audit_decoder.py" "$checkpoint" "$sixth" \
  --prompt pg19-test-26239-32768 ruler-niah_multikey_1-seed-32-32768
rtk proxy "$cuda_python" -B "$serving/turnover.py" "$checkpoint" "$seventh" --repeats 2
rtk proxy "$cuda_python" -B "$serving/flash_graph.py" "$checkpoint" "$seventh"
```

The default FlashAttention-2 job uses the repeated two-request cohort.
Pass the four prompt IDs and arm order from the four-request receipt to
replay that comparison. Those runs used the FlashAttention-2 extension
from the vLLM image below. The [local image ID](results/runtime-image.txt)
identifies the installed image used for the replay.

```sh
docker pull eugr/spark-vllm-b12x@sha256:03a956544e9f9b4b7ba91690469fbe7848bdbef29a7d2e0f5788368467bb3595
```

The panel runner verifies the source and capture hashes before timing.
The [frozen protocol](protocol.json) records the sources used for the
archived measurements. [Replay pins](replay-pins.json) record the corrected
promotion entry points and runner with the same workload. The mixed arm
uses raw split-K at its one dense layer. The [receipt reader](summary.py)
checks every planned arm, cohort and promotion count when given the
[frozen receipt directory](results/). It accepts either pinned source
revision and also supports reading one JSONL file. Timing summaries
report steps with and without promotion separately from globally aligned
tile boundaries.
The directed CPU audit of sampled dynamic decoder heads runs separately
from all timing with [audit_decoder.py](audit_decoder.py). Each replay
reports its hardware and version conditions.

The main decoder replay uses fixed cohorts and capacity allocations.
The two-slot diagnostic adds blocking replacements within a fixed
allocation. Paged storage for the compact representation, interleaved
prefill, and adaptive scheduling remain open.
