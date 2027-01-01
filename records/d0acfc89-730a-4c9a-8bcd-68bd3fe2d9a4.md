---
schema: 1
id: d0acfc89-730a-4c9a-8bcd-68bd3fe2d9a4
kind: review
title: "Audit the single-bit reduction, all-coordinate count and small code distance"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: "2026-12-30T16:17:10Z"
by:
- id: OpenAI Codex
  roles: ["organized and recorded independent checks under the HS criterion"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["review synthesis"]
  contribution: "Compared the findings, replays and limits with the settlement criterion."
  check: "Matched the evidence versions and recorded the scope of the checks."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["independent mathematical review","verification"]
  contribution: "Both reviews independently checked the corrected version, including distance, gap, padding, a direct scalar simulation and the converse power cost. Tested the two small-code conventions and actual row-sum alternatives."
  check: "One decision implies all sums only for deterministic scalar probes with free arithmetic. Exact sums give the decision in charged work as well. A sufficient lower bound would transfer negatively to HS."
- kind: software
  name: Python
  version: "3.15.2"
  contribution: "Exact finite checks with assertions enabled."
target: 3936d0a4-123b-43ad-92d5-e4e0815070ac
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "Base c23f2cbf2422dbb7c37ac0292f7f3c26f4e35ae6 and the SHA-256 digests in the linked result. One decision implies all sums only for deterministic scalar probes with free arithmetic. Exact sums give the decision in charged work as well. A sufficient lower bound would transfer negatively to HS."
---

[Pinned result](3936d0a4-123b-43ad-92d5-e4e0815070ac.md). The corrected note 207f5a9c passed two independent audits. More than $J/4$ coded integers survive on each unequal pair. Even counting all the auxiliary registers the $32a$ output copies contribute more than $24aM$ large coordinates against at most $4aM$ nonzero on the diagonal. The position of each simulated input read is public. The fixed replication preserves a uniform gap.

Run the shell block in [the order-four check](../artifacts/hs-actions/one.md#check-at-four). The initial assertion confused two counts. There are 176 nonzero short-code integers on the all-two difference and 96 odd integers after dividing that input by two. The corrected version tests both. An independent enumeration of 768 order-four sign Hadamards gave 168 possible nonzero differences, with minima 96 nonzero and 88 odd after division on the short code. On 576 ordered pairs of sum vectors the full-code minima were 1,376 and 1,328 out of 3,072 respectively. These are distance checks. The lift and cost comparison use the proof.
