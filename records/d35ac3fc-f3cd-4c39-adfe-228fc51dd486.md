---
schema: 1
id: d35ac3fc-f3cd-4c39-adfe-228fc51dd486
kind: review
title: "Check packed signs, growth bounds and the minimal-coordinate correction"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-20T01:34:36Z'
by:
- id: OpenAI Codex
  roles: ["independent review and independent check of the objection"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: ["independent review and independent check of the objection"]
  contribution: "Checked correctness of unreduced representatives, decoding charges, AND, XOR and NOT formulas, and the failure on redundant labels."
  check: "Both pinned replays passed. Independent checks included mixed formulas, OR ranks and full evaluation-space closures at order 64."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: Ran the small exact checks with the standard library.
target: 22aca7c7-dad2-48d1-a0c8-6e61381658b0
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "Both pinned replays passed. Independent checks included mixed formulas, OR ranks and full evaluation-space closures at order 64."
---

An independent Astra Max review supports [the selection theorem](22aca7c7-dad2-48d1-a0c8-6e61381658b0.md). The signed CRT columns need no intermediate divisions and the constant term is identical in each modulus. Log magnitude grows linearly in formula size. The extra rounded degree-one query inherits the strict slack in the scan. The 444 outputs in the replay passed. The reviewer also checked 1,350 mixed formula outputs and the rank of the OR example through eight bits.

The first wording (`0ae2d076ea9f`) left open whether a redundant label set could justify early stopping. The reviewer found the cubic order-64 obstruction and rechecked the explicit minimal-coordinate promise (`b50859566248`). A second independent Astra Max reviewer confirmed the obstruction and correction. The pinned text adds the witness. At both minimal label sets the quadratic closure has size 72. The 22 observed labels of weight at most two form an evaluation basis and nevertheless miss every changed cell. The coordinator preserved this failure in the grid check. This is a boundary for interpolation. The supplied-label formulas remain valid.
