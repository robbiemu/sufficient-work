---
schema: 1
id: "a3d5ee1b-e1de-4d7e-bdb8-3a575b70bb33"
kind: result
title: "A nearby complementary table can make rectangular residual repair cheap"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2027-01-01T05:16:16Z'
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
  roles: [investigation design, synthesis]
  contribution: "Selected the completion test as a check on the rectangular adversary and clarified the input error budget."
  check: "The probe upper bound uses a public reference in fixed column order, allowing unknown signs. The charged result requires a Walsh reference and supplied budgets. Neither gives a general square lower bound."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [mathematical development]
  contribution: "Derived the public-reference sampling argument and catalogue distance lower bound. Added charged recovery with unmarked corruption of the residual at Walsh."
  check: "The probe upper bound uses a public reference in fixed column order, allowing unknown signs. The charged result requires a Walsh reference and supplied budgets. Neither gives a general square lower bound."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Replayed the Walsh residual example."
outcome: partial
source: records/c7b25dac-eb53-4233-bb77-2274f4e21989.md
artifacts:
- path: artifacts/hs-heavy/complement.md
  sha256: 947a4b549a092676f7f23d8b2149e00efcc33e4881ba275a24d8d540c1ecf665
---

Let $X$ be $h\le\sqrt n$ rows of a square sign Hadamard. Given $X^\top e$, recover $e$. If all but $O(n/h)$ other rows match a public reference up to signs and $O(n^{3/2}/h)$ changed cells in total, [one batch of near-linear scalar probes](../artifacts/hs-heavy/complement.md) suffices with free computation. The rectangular hard construction can exclude any small preset catalogue at that distance.

For a Walsh reference, the charged algorithm costs $\widetilde O(n+h\min(n,L^4+hr))$ at the stated coefficient bound $L$, with a supplied bound $r$ on unmarked residual errors satisfying $16hr\le n$. This uses bounded integral $e$ and the identified panel. Neither the residual nor a useful reference is supplied in HS.

[Research direction](c7b25dac-eb53-4233-bb77-2274f4e21989.md) · [Independent review](34fdaed2-135b-43f3-8130-a9f478155d2e.md)
