---
schema: 1
id: a2cf4bd8-bdee-404f-a383-46eba3224cee
kind: result
title: "Exact row sums are equivalent to finding a well-conditioned anchored line"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: "2026-12-30T15:13:25Z"
by:
- id: OpenAI Codex
  roles: ["constructed the five-register line and proved the bidirectional reduction"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["mathematical development","synthesis","replay"]
  contribution: "Designed the line, gap argument and decoding. Used adaptive comparison to handle sign-only reporting. Ran the integer checks."
  check: "Checked the limits of the claim and the independent reviews."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["implementation","independent mathematical review"]
  contribution: "Implemented the exact replay from the stated construction. A separate reviewer checked the line, both converse directions and a different example."
  check: "Equivalence for deterministic charged near-linear computation and for probes with free arithmetic. A lower bound in probes transfers to HS by amplification. No lower bound of the required magnitude is shown."
- kind: software
  name: Python
  version: "3.15.2"
  contribution: "Exact finite checks with assertions enabled."
outcome: partial
source: records/26ba8d24-c1bc-4b06-9195-07695e2f8237.md
artifacts:
- path: artifacts/hs-actions/line.md
  sha256: 776471275eb3b0805df200cfae8310b53c417b5cab02051e30e2d02260aca276
- path: artifacts/hs-actions/line_check.py
  sha256: ba16ce07f7f786610493a96d4d7854cb14a222061d9aec890b077791eaac9f00
---

In a [half-size submatrix with nullity one](../artifacts/hs-actions/line.md), one known anchor, a uniform leverage upper bound and a fixed positive singular gap, finding a unit vector to residual $n^{-2}$ is equivalent at near-linear scale to computing all exact row sums. The same holds for just the signs of the oriented line away from magnitude $n^{-2}$ with polylogarithmically many additional errors. The reduction back to sums uses ratios or [biased majority comparisons](../artifacts/hs-actions/threshold.md). The reverse direction uses a power iteration with a large absolute constant.

This pins down the cost of one part of the [dense request](../artifacts/hs-actions/dense.md). In higher dimensions a projected coordinate need not be long after normalization into the box.

[Independent review](ea051b2f-9592-42c8-9628-a620ef4ccb91.md).
