---
schema: 1
id: 14d9c7f8-aaf9-4b99-babf-df17be498edf
kind: review
title: "Checking noisy pivots, the score and repeated sign corrections"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-30T03:42:22Z'
by:
- id: OpenAI Codex
  roles: ["organized and recorded independent checks against the HS criterion"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["review synthesis"]
  contribution: "Compared the independent checks, scope and remaining costs with the question."
  check: "Recorded the evidence versions and separated the finite checks from the proof claims."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: "6.3"
  roles: ["independent mathematical review","verification"]
  contribution: "Fresh Max reviews checked the panel, both rank arguments, the symmetric predictor, grid comparison and the dyadic contraction. A separate review verified the added rank arguments after the scope correction."
  check: "Supports one scored move or sharp signing in the specified regimes with scalar reads and bounded products. The larger-error case requires a separate correction condition for sharp signing. No general product algorithm follows."
- kind: software
  name: Python
  version: "3.15.2"
  contribution: "Replay of the finite examples in the current worktree."
target: 36f186c2-ee67-4cc2-8a0c-cdf1e2a32642
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "Base 49251a3092ecd916ef57f698bffc1fe02901c635 and the SHA-256 digests in the result. Supports one scored move or sharp signing in the specified regimes with scalar reads and bounded products. The larger-error case requires a separate correction condition for sharp signing. No general product algorithm follows."
---

[Pinned result](36f186c2-ee67-4cc2-8a0c-cdf1e2a32642.md). A row with a stable basis vote can still be predicted badly from the other side. More than $R$ such failures force a new physical row or column. The second argument uses a single bilinear predictor. Its signed quadratic term cancels the expected deficit in a grid step. Initial weights remain $1/(2mn)$ when extra cap tests are added. The two contributions to the contraction ratio are $\widetilde O(n^{-7\gamma/8}Q^{-1/4})$ and $\widetilde O(n^{-7\gamma/4})$ while $Q$ exceeds an inverse polylogarithm. The inner-product condition for a transpose correction concerns distinct **indices**, including any repeated rows. The scored claim explicitly needs inverse-polylogarithmic tolerance for the stated rounding grid.

Run <code>python3 -B artifacts/hs-cube/panel_check.py</code>. The first table is binary and need not be Hadamard. Failure counts 162, 162, 2 persisted under a stricter threshold. On Walsh at order 32 the returned point has squared length $21/8$ and score quotient $5/42<1/8$. Independent checks tested 16,384 basis systems, 835 sparse residuals and all 65,536 sign words on the given half. Further checks included a rank-two binary table of order 8,192, 480 small decomposition cases, 4,096 grid updates and the order-four Walsh example. These are tests of components. None runs the large-constant algorithm end to end.
