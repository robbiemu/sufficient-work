---
schema: 1
id: b9de58a5-13ca-4a6f-aa0c-8dcc82de94b6
kind: review
title: "Discounted walk, weighted phases and a check of every mixing proportion"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: "2026-12-30T19:28:21Z"
by:
- id: OpenAI Codex
  roles: ["assembled independent review evidence for the HS question"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["review synthesis"]
  contribution: "Compared the review with the stated claims and the work charged by HS."
  check: "Recorded the evidence, assumptions and scope of the independent checks."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["independent mathematical review","verification"]
  contribution: "Fresh reviewers audited each walk, the cost including rational encodings, and the combination with prefactor rounding. A separate review recomputed the finite controls independently."
  check: "Asymptotic bounds with large constants. A near-linear public predictor circuit is supplied or charged for. Finite tests do not simulate an asymptotic walk."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Standard-library checks of the finite arguments with assertions enabled."
target: 41fec23c-0b8a-4064-b3c4-c6157dab6023
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "Under the stated input conditions the deterministic mask covers all allowed tables simultaneously in charged near-linear work. The bound depends on the bank and distance."
source: records/41fec23c-0b8a-4064-b3c4-c6157dab6023.md
---

On the predictor proof the reviewer confirmed the signed second moment comparison, filter and discount estimates, final rounding and packed arithmetic. Abstract operation (5) uses cheap denominators and polylogarithmic bit bounds for the encoded coefficients as in its applications. The reviewer tested 40,272 predictor-mask pairs on order four, a filter with trace $65/64$ and squared restricted norm $1/128$, 320 packed evaluations and the earlier CRT and cube replays.

The second reviewer checked the early weighted potential, the late geometric bounds and the older [Gaussian prefactor proof](../artifacts/h-geometry/rounding.md) used only on the observed part. Norms in the final mixture are measured before renormalization. Checks included all 768 order-four Hadamards against Walsh, 256 sign choices at order eight and 416 packed sums. The independent mixture example in the replay has $n=4096$, 22 observed columns, and raw peaks 64 overall, 12 on these columns and 76 on their complement. The squared bound $144192/7469$ is strictly below $2\ln(16384)$ for every mixing proportion. Without agreement, a single switch can align the 22 entries. A separate reviewer recomputed the sums directly and checked the smaller filters. The replay tests these ingredients, without proving a worst-case bound by experiment.

`python3 -B artifacts/hs-flags/profile_check.py`

[Result and pinned evidence](41fec23c-0b8a-4064-b3c4-c6157dab6023.md).
