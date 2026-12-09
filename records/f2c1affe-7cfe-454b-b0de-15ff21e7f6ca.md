---
schema: 1
id: f2c1affe-7cfe-454b-b0de-15ff21e7f6ca
kind: review
question: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
target: 4d8bad01-bc49-486c-a4b0-47e10b86300c
criterion_revision: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
verdict: reproduced
at: '2026-12-08T13:50:00Z'
title: Independent native omission, root subtraction, and word audit
verification: Recomputed samples and actual BF16 and FP32 operands with independent exact integers and directed 160-bit MPFR, checked binomial quantiles and moment ratios, and tested root-only slack and an unsupported-cap counterexample.
source: artifacts/kv-cache-reuse/rolling-pilots/projected-bounds/review/omission/audit.md
by:
- id: OpenAI Codex
  roles:
  - independent review in a fresh context
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.2 Astra
  client: Codex
  version: '6.2'
  roles:
  - independent proof and arithmetic reproduction
  contribution: Reproduced the two audit and two rank controls, checked the actual emitted words, and derived a blind-complement fixture for unsupported caps.
  check: The 16 reconstructed output vectors have realized errors within 0.619% of original weighted RMS and the full audits reproduced their pinned receipts.
artifacts:
- path: artifacts/kv-cache-reuse/rolling-pilots/projected-bounds/review/omission/independent.json
  sha256: 07d9cfedc9730a7a04ba29f056d1c1dcc18b5984aeb8c302e8bd83da95691367
---

The independent cap audit reproduces both confidence budgets and exact dense fallback paths. Removing all live residual sums and using a single whole-mass upper inflated by 270 ppm cold or 112 ppm at seal preserves all eight 1%-ranked word hashes and earned stops. A hidden BF16 score spike gives a counterexample to interpreting an audit with an unsupported pointwise cap as an upper mass estimate. The two native controls still require a sealed-key scan in their bound and high-set producers, so this result leaves K3 open. [Pinned audit and reproducible fixture](../artifacts/kv-cache-reuse/rolling-pilots/projected-bounds/review/omission/audit.md)
