---
schema: 1
id: 51d6ceb3-dda2-4bde-ac41-bb186ca42df3
kind: review
title: "Independent replay of the leaf-width and whole-tile ledgers"
question: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
at: '2026-12-07T01:13:29Z'
by:
- id: OpenAI Codex
  roles: ["independent verification of the paired replay"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: "GPT-6.2 Sol"
  client: Codex
  version: null
  roles: ["independent replay", "numerical and ledger audit"]
  contribution: "Ran both receipts in a fresh context and checked per-call accounting with rational arithmetic. Independently rebuilt the spatial layout, BF16 scores, and stopping decisions on eight stratified calls."
  check: "Both gzip receipts reproduced byte for byte. All eight operand checks reproduced the exact sampled masks, levels, oracle and stored-bound counts, and tile ledgers at all four tolerances."
target: 287745a1-7fe3-434a-a239-449992efcfcd
verdict: reproduced
criterion_revision: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
verification: "Reproduced the 1,024 seventh-panel rows and 16 archived-subset rows, checked the header-price ceilings, and compared exact row and tile fetches on the same sample demand. Pivot and final levels are granted, and K3's ordinary missed-mass criterion remains open."
---

Both receipts match the pinned SHA-256 digests in the result. The independent calculation recomputed p95 as rank 122 of 128 within each workload and certified the stated ceilings against $84m$ bytes for $m$ pool rows. Li's figure is a modeled fixed scan overhead. Exact candidates, refinements, and window reads have additional costs. [Receipt and commands](../artifacts/kv-lazy-tree/README.md) · [Li's traffic accounting](https://arxiv.org/html/2610.24991v1#A2)

The exact-dot check spans both workloads, layers, groups, and four tolerance levels on each of eight frozen queries. On RULER seed 39 at layer 27, group 0, offset 45, the 5% reference sampled 3,346 of 31,872 pool rows. They touch every chronological 128-row tile and 30,592 rows after spatial packing. On PG-19 book 30752 at layer 0, group 1, offset 36, 1,688 samples touch 11,904 chronological or 11,648 spatial rows. Finer splits stay within each original 32-row root, and each physical tile covers four complete roots. The tile membership is invariant as those roots are refined. [Independent operand check](../artifacts/kv-lazy-tree/audit_operands.py)
