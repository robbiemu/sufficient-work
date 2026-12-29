---
schema: 1
id: 2d453dc2-4fbd-4dce-a6f4-baadcec88362
kind: review
title: Independent replay of parent choices and the first strict crossovers
question: c75afd13-1451-47a0-9fdb-85c52ca1ef92
at: '2026-12-28T16:32:06.282161Z'
by:
- id: OpenAI Codex
  roles:
  - independent checks
  - review synthesis
ai_use: used
tools:
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6
  version: null
  roles:
  - review synthesis
  contribution: Recorded the checks and their limits from the separate review contexts.
  check: Compared the review findings with the stated criterion and reran the linked
    checks.
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6.3 Astra
  version: '6.3'
  roles:
  - independent review
  contribution: A fresh Max context independently reconstructed the winner choices
    and used dynamic programming for the cut budgets.
  check: All 72 ratios, severe counts and first strict crossover budgets reproduced.
    The saved calibration costs do not price access to held-out answers.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Summed archived squared errors exactly and compared all budgets for
    allowing one change per parent.
target: 7d359986-afc5-450d-9d2c-efa67ebd4842
verdict: reproduced
criterion_revision: 4a6fa615-aab3-48ae-97f3-97ba5c9ebda7
verification: All 72 ratios, severe counts and first strict crossover budgets reproduced.
  The saved calibration costs do not price access to held-out answers.
source: artifacts/h-followup/verification.md
artifacts:
- path: artifacts/h-followup/verification.md
  sha256: c7513e9d30c699ddc596a8ceb1e4e6d33fbef7be5461da948514658b59499554
---

For the [archived comparison](7d359986-afc5-450d-9d2c-efa67ebd4842.md), the reviewer enumerated ordered winner pairs at each of the eleven cuts. Dynamic programming over the 128 parents reproduced the first strict crossover for every domain and table. The independent totals, severe counts and budgets agreed with the [published calculation](../artifacts/h-followup/output.md#boundary-with-one-change-inside-a-parent).

The [checks](../artifacts/h-followup/verification.md#independent-checks-and-limits) distinguished calibration winners from the separate single-draw control and checked the archived costs and held-out identifiers. The measured brackets concern the original fixed selector and searches. No timed selector was given access to the evaluation scores. The [H2 criterion](4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) remains open.
