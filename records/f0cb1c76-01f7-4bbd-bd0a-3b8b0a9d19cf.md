---
schema: 1
id: f0cb1c76-01f7-4bbd-bd0a-3b8b0a9d19cf
kind: review
title: "Checking the common kernel through nested changes of order"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-31T15:19:21Z'
by:
- id: OpenAI Codex
  roles: [review synthesis]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [review synthesis]
  contribution: "Compared the independent checks with the stated conclusions and the unrestricted HS criterion."
  check: "Recorded the assumptions, examples and limitations of the independent checks."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [independent review]
  contribution: "Challenged promise extension on survivors, charge to inactive endpoints, common right kernel, previous answers and order loss."
  check: "Batches with fresh legal flag responses, not the internal reads or state of a specified implementation."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Standard-library checks of the stated examples."
target: 00a07aef-5e61-4ef3-8585-c5a79a3fda96
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "The independent checks support the bound after correcting the normalization of changed area and clarifying the cover charge."
source: records/00a07aef-5e61-4ef3-8585-c5a79a3fda96.md
---

The first audit caught a normalization error in the description of the final switch. A change of area $k$ at order $k$ becomes one of area $h$ at order $h$, preserving area divided by order. Both endpoints of every covered interaction now explicitly count, even the inactive endpoint. Fresh audits checked the final revision.

The reviewer embedded all 768 order-four sign Hadamards twice at expansion factor four per step. The resulting order-64 matrices were distinct, all shared the tested forward and transpose products, and the stacked differences from embedded Walsh had rank four. Run `python3 -B artifacts/hs-lift/network_check.py` for the related one-step example. Neither example tests the asymptotic compiler.

[Result and pinned evidence](00a07aef-5e61-4ef3-8585-c5a79a3fda96.md).
