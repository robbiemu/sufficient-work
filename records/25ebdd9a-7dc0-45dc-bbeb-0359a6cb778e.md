---
schema: 1
id: 25ebdd9a-7dc0-45dc-bbeb-0359a6cb778e
kind: result
title: "Larger flag budgets can defeat refinement that preserves every current possibility"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: "2026-12-30T19:15:29Z"
by:
- id: OpenAI Codex
  roles: ["identified the width constraint in the sparse decoder and coordinated the stronger tests"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["mathematical synthesis","research record"]
  contribution: "Derived the uniform support-function obstruction for costed coefficients. Separated the varying-point and fixed-action conclusions."
  check: "See the linked review for proof checks and limitations."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["mathematical development","independent review"]
  contribution: "Independently checked the cost estimate, extended the obstruction to nonlinear decoding and adaptive changes in representation and verified the Walsh example in another context."
  check: "The arguments do not apply to choosing just one new point using other information, nor give a probe lower bound for HS."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Standard-library checks of the finite arguments with assertions enabled."
outcome: partial
source: records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md
artifacts:
- path: artifacts/hs-flags/budget.md
  sha256: 43da0584c9dff484514a04be05bb54db77a6f8ce43886e980c35549d9ccb873a
- path: artifacts/hs-flags/width.md
  sha256: be9f50acd2388acb5287c3f4d22f4bee22b14a690cbb4e9308ec36dc67952714
- path: artifacts/hs-flags/carry.md
  sha256: 8135ed1376015918d7d063ced947eb93863910f9f92a6fbad79aa02356b5834d
---

The [coefficient bound](../artifacts/hs-flags/budget.md) rules out absorbing arbitrary affordable sparse errors into a fixed contraction of a linear image of the box at polylogarithmic peak cost. [Nonlinear decoding](../artifacts/hs-flags/width.md) from a single report can also fail even with coupled representations. The bounds require an inverse-log or larger fraction of wrong flags and the stated resolution.

Even allowing **adaptive changes of layout**, [keeping every currently compatible point](../artifacts/hs-flags/carry.md) at both anchor scales forces a history on a genuine Walsh slice whose final center loses a polynomial factor when scaled back into the box. Getting just one feasible point at each stage might avoid the loss. The larger-error fixed-action procedure permits a polynomial intermediate peak, and has no free displacement.

[Independent review](40853687-442f-422f-8962-6d3dc44e93b7.md).
