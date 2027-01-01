---
schema: 1
id: d6afa45c-377d-4ec5-b9fe-ee9a8dbd0225
kind: result
title: "Searching through hidden layouts and by correlation at an arbitrary regular center"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: "2026-12-30T19:15:28Z"
by:
- id: OpenAI Codex
  roles: ["combined the adaptive methods and separated their access promises"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["mathematical synthesis","research record"]
  contribution: "Compared the scope of the two methods, tracked the rank disperser dependency and separated detection from full reconstruction."
  check: "See the linked review for proof checks and limitations."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["mathematical development","implementation","independent review"]
  contribution: "Developed the hidden-layout learner and cancellation proof, implemented a separate finite replay and derived the panel methods with and without a seed."
  check: "The hidden construction assumes nested affine replacements. The general panel cost can reach a full scan."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Standard-library checks of the finite arguments with assertions enabled."
outcome: partial
source: records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md
artifacts:
- path: artifacts/hs-flags/hidden.md
  sha256: 39aab2419d213ead29a90e28b979175eb7a94a80de43eafd688a306923956384
- path: artifacts/hs-flags/hidden_check.py
  sha256: bfc0ea4d5e7a304c8682a83f1e6cd8227a0a2ecded71b596aec52dfed502e9ff
- path: artifacts/hs-flags/switches.md
  sha256: e79466df8aba58d9fab51039d58a7fe3af22aefe4035e041a2134349bfc3cc60
---

Even arbitrary signed permutations of both axes do not make the [single hidden path](../artifacts/hs-flags/hidden.md) a super-near-linear obstruction. Assuming the [reviewed rank disperser](267be07d-45c6-4506-bbff-863c1dada62d.md), $O(\log^2 n)$ adaptive rounds and near-linear work recover its circuit. Even when an additional minimum switch crosses the regions, a sum-changing switch from a regular member of the class can be detected at this cost. The detector accepts every regular table.

For an arbitrary regular center, [correlation panels](../artifacts/hs-flags/switches.md) recover both supports given one abnormal row in $O(na^4\log^5(2n))$ work for $a$ abnormal rows. Without a seed, a bound $a\le h$ gives a probe cost $O(nK(B)h^3\log^4(2n))$ on the observed table $B$. Both can be capped at a full scan. The second construction needs no estimate of $K(B)$ but can be expensive when many pairs correlate on one common subset.

[Independent review](7a8a2ae2-f6ba-4718-ac1c-0ffbc1e0898d.md).
