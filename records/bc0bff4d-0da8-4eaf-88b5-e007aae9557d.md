---
schema: 1
id: bc0bff4d-0da8-4eaf-88b5-e007aae9557d
kind: review
title: Audit of entropy, timeout lists and deterministic cleanup
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T18:11:04Z'
by:
- id: OpenAI Codex
  roles:
  - checked the entropy converse and its assumptions
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles:
  - review synthesis
  contribution: Matched the independent review to the file and source reductions.
  check: Distinguished the existential change of policy from a guarantee for given paths.
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles:
  - independent mathematical review
  contribution: An independent Max reviewer retraced the finite minimax, tape and list arguments, uniformity over orders and thresholds.
  check: Checked both alphabets and exact recovery from the complementary pivot minor.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Used independent in-memory parity and matrix checks.
target: d99df22e-5990-4be9-93f7-bc21f2efcfc5
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: Supports pooling-tail.md 0f53b4b8 on 873c15e. Entropy alone in the stated setting yields randomized identification. The deterministic consequences use the additional tail or support assumptions.
---

The reviewer verified the amplification at the physical width, one fair slot bit per block even when the support is hidden, the bound on simultaneous timeouts, finite minimax and the direct-sum depth adversary. Outside the integer-valued variation experiments a policy can always use the original deterministic selector. A randomized identifier alone would not supply that fallback.

Checks covered both alphabets at orders 2, 4, 8, and pivot recovery for all 768 order-four sign Hadamards at each dimension. A dependent vector in a scratch basis tripped the rank guard before the check and was replaced with an independent vector. No issue with the [proof](d99df22e-5990-4be9-93f7-bc21f2efcfc5.md) remained. No arithmetic-time conclusion follows.
