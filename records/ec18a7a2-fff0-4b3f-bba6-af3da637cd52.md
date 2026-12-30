---
schema: 1
id: ec18a7a2-fff0-4b3f-bba6-af3da637cd52
kind: result
title: "A single orthogonal circulant with every shift protected"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-30T03:01:26Z'
by:
- id: OpenAI Codex
  roles: ["derived an all-shifts construction and a short list for later scores"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.3 Pro
  client: ChatGPT
  version: "6.3"
  roles: ["mathematical guidance"]
  contribution: "The side discussion suggested the auxiliary basis and the trace average after robbiemu proposed returning to circulants."
  check: "The scope and independent checks appear in the linked review."
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["mathematical derivation"]
  contribution: "Combined the joint phase calculation with merge trees in a Laurent ring, an aggregate rough walk, smooth coefficients, interval comparisons and a second moment list of shifts. Added the rectangular comparison check and corrected the root score."
  check: "Checked the scope, costs and examples against the prior work and the independent reviews."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["implementation","independent mathematical review"]
  contribution: "A High context implemented the ordered Laurent expansion and numerical controls. Two fresh Max contexts challenged the algorithms and rechecked the test corrections."
  check: "Supports deterministic construction and post hoc choice in the exact-real circuit model, and bounded-product selection under the dictionary promise. No general charged circuit for a raw table follows."
- kind: software
  name: Python
  version: "3.15.2"
  contribution: "Finite shift, moment, normalization and weighted comparison controls."
outcome: partial
source: records/7725d63d-4908-428d-8d3e-359e672a6b75.md
artifacts:
- path: artifacts/hs-cube/shifts.md
  sha256: 3a8d28d2f7aacc03ac9de814db7cc8e0f887b3a46f1e1177ce45b11a59d20e2b
- path: artifacts/hs-cube/shift_check.py
  sha256: 0f0ddb407604912710881097186769dbb69b599da74e8bb51b5f6d651df101cb
---

robbiemu proposed revisiting circulants. In the [side discussion](7725d63d-4908-428d-8d3e-359e672a6b75.md) the suggested use was as an auxiliary basis while keeping the supplied transform. Given a circuit for $N$ test rows of norm at most one on $k$ coordinates, [one real orthogonal circulant](../artifacts/hs-cube/shifts.md) makes **all** $Nk$ projections after scaling by $\sqrt k$ at most $\sqrt{2\ln(4Nk)}$ in magnitude. This includes both boxes on live inputs if the coordinates are among the tests. The method uses $\widetilde O(S+N+k)$ exact-real work for a circuit of size $S$ realizing rational entries to the stated precision with short common denominator.

After signed weights of total absolute value at most two arrive, the algorithm finds a column scoring at most the full mean plus $\max(2,N,k)^{-5}$. The whole basis can be reused. A [short list of its shifts](../artifacts/hs-cube/shifts.md#one-short-list-from-the-same-circulant) simultaneously protects all pairs of dictionary rows. For unknown combinations of bounded total absolute price this permits choosing a shift using short integer inputs to the actual table. Product acquisition is still charged separately.

[Independent review](fa415641-9ba9-4a2d-a469-c302bde951da.md).
