---
schema: 1
id: "0a979bea-dbc4-45bc-bbcc-23f6f3eb1253"
kind: result
title: "Keeping the same observed bit defeats even repeated affine address changes"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2027-01-01T05:29:57Z'
by:
- id: OpenAI Codex
  roles: [mathematical development, synthesis]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [mathematical development, synthesis]
  contribution: "Proved the large-order obstruction by splitting the modulation over the old subspace and a disjoint coset."
  check: "The prescribed two starting words and one fixed offending bit in each branch. Affine address bits may change. A free external character solves this example."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Checked all affine frequencies and both signs in both branches by sparse Walsh convolution at orders 256 and 4096."
outcome: partial
source: records/c7b25dac-eb53-4233-bb77-2274f4e21989.md
artifacts:
- path: artifacts/hs-heavy/bit-limit.md
  sha256: 7b750cc24c255496937639d6df4a044a3b67a9bb6d443d68f1ba611aebcc73a2
---

[One observed row bit](../artifacts/hs-heavy/bit-limit.md) used against any affine binary address can fail in both branches for all $n=16^k\ge4096$. In one case the product stays inside the bad subspace. In the other at least half of the offending coefficient survives. Keeping the same observed bit through many such steps just adds the affine bits. This does not address a new observed row following a fresh product.

[Research direction](c7b25dac-eb53-4233-bb77-2274f4e21989.md) · [Independent review](5834acfb-2e1c-450a-8dfd-5aa877c838dc.md)
