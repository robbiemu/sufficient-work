---
schema: 1
id: 5b465d36-2bce-4a2e-adad-e3dfac0ee5ea
kind: result
title: Growing-cache Qwen decode beats split-K in long two-request cohorts
question: bb26c2ab-372c-4e78-87b8-03d29d1822b7
at: '2026-12-06T17:11:58Z'
by:
- id: robbiemu
  roles:
  - set the follow-up question and provided Spark access
- id: OpenAI Codex
  roles:
  - designed the comparison, implemented the replay and checked the receipts
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.2 Astra
  client: Codex
  version: '6.2'
  roles:
  - promotion proof, growing reader and verification
  contribution: Implemented the GPU geometry and live cursor paths, investigated
    request replacement, and independently audited arithmetic and cache visibility.
  check: Verified directed BF16 comparisons, graph replay and host/device schedules.
- kind: model
  provider: OpenAI
  name: GPT-6.2 Sol
  client: Codex
  version: '6.2'
  roles:
  - full-model benchmark and controls
  contribution: Implemented the lossless control and frozen receipt checks for
    the Qwen decode replay.
  check: Independently recomputed timing, output, and coverage summaries.
- kind: software
  name: CUDA
  version: '13.0'
  contribution: Ran successive full-model steps and tile promotion on NVIDIA GB10.
outcome: partial
source: artifacts/rekv-engineering/serving/README.md
artifacts:
- path: artifacts/rekv-engineering/serving/protocol.json
  sha256: bd5e6f5e7f737bebbcffc812f4f00f29bf5e9be04bbdc010906065b9991f7738
- path: artifacts/rekv-engineering/serving/results/long-paired.jsonl.gz
  sha256: 5b038b24f3de7e3414f17efb44c8e179a0a57d0dbe6c4aa3ee2e8a8900730139
- path: artifacts/rekv-engineering/serving/results/promotion.jsonl.gz
  sha256: ebdd62029964d577311beb1f586a20e263d6366c9b26785594ca4fcd0dff696e
- path: artifacts/rekv-engineering/serving/results/audit-decoder.jsonl.gz
  sha256: b17ee2a8773a2930e2bdae0d7b71bd54606a2193dc38d9727d4a8a8709b68a78
- path: artifacts/rekv-engineering/serving/results/turnover.jsonl.gz
  sha256: 6492cea1cd08ba29a655706af65d591b0e9447ba82b89a8f9a6397d07edb0c9e
- path: artifacts/rekv-engineering/serving/results/flash-graph-paired.jsonl.gz
  sha256: 2d5a256d2250a9262ff35b9f4c85690daa5c9ba57b2684e895b9c4ebae590587
- path: artifacts/rekv-engineering/serving/results/flash-graph-four.jsonl.gz
  sha256: 3df12e992e202ab07be27f5e351404eb03ee7fee813f9c7d69e07ba6825428b9
---

On GB10 the CUDA graph appends new Qwen2.5-1.5B-Instruct pairs on device
and promotes whole 128-row tiles while retaining exact BF16 backing.
The full-model step runs all 28 layers through logits and argmax.
The three fixed two-request cohorts each run 256 measured steps near
32K, covering two promotion boundaries. Immediate compact reduces
total wall time by 2.2–5.4% versus lossless packed split-K and by
3.8–6.1% versus raw split-K. Staggering reduces the maximum scheduled
promotions per step from 112 to one and is faster at five of six
aligned boundary steps. [Protocol and timing receipts](../artifacts/rekv-engineering/serving/README.md)

Each compact schedule wins against both controls on four of six
single-request traces. Immediate compact is 12.5% faster than lossless
packed in one four-request cohort made from two of the tested pairs.
Both compact schedules lose to both controls in the two 8K cohorts.
The compact state keeps raw backing and adds 51.9% to resident KV
capacity before scratch at the tested near-32K length. Native Flash
is faster than staggered compact in the matched eager comparison.
Repeating two near-32K cohorts with vLLM's FlashAttention-2 kernel
inside the same Qwen CUDA graph, staggered compact takes 8.6% less
total time for two requests and 15.8% less for four.

Attention pressures certify each layer on the operands it actually
receives. Teacher-forced token agreement and free-running rollouts
measure accumulated changes empirically. The frozen timing experiment
uses fixed cohorts. A deployed scheduler's allocation, overlapping
prefill and adaptive scheduling remain open. In a separate turnover
diagnostic, the same graph accepts two blocking replacements with
fresh-allocation logit parity. Staggered compact takes 2.8–3.2% less
decode time against raw split-K in the phase with one long and one
short request. Prefill dominates the synchronized admission pauses.
