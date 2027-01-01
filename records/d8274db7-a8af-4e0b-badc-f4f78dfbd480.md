---
schema: 1
id: d8274db7-a8af-4e0b-badc-f4f78dfbd480
kind: result
title: Observed Paley histories control search widths and swap counts
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T03:46:10.050967Z'
by:
- id: OpenAI Codex
  roles:
  - proof
  - synthesis
  - numerical checks
ai_use: used
tools:
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6
  version: null
  roles:
  - proof
  - synthesis
  - numerical checks
  contribution: Combined the normalized pair bijection, entropy bound and incidence
    construction with two search algorithms.
  check: Compared both orientations, the incidence injection and all 42 maxima against
    independent checks.
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6.3 Astra
  version: '6.3'
  roles:
  - arithmetic analysis
  - implementation
  contribution: Astra examined the linked character sums and incidence bounds and
    developed the joint moment census.
  check: Checked the quartic against direct intersections and replayed the fixed-core
    witnesses.
- kind: software
  name: Apple clang
  version: 21.0.0
  contribution: Built the single-process C++17 enumeration and checks.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Evaluated the exact finite fixtures and independent checks.
outcome: partial
source: artifacts/h-paley/joint-search/width.md
artifacts:
- path: artifacts/h-paley/joint-search/width.md
  sha256: 3a76291510f19f3340e97cb02f87c0b6f8b7f6465cec58aee6b680a5afad4a3e
- path: artifacts/h-paley/joint-search/arithmetic.md
  sha256: a1ea48929058bd0fcae00f75b9e211dcbe4554d207a4342c2ca08c117e19ab87
- path: artifacts/h-paley/joint-search/joint2.cpp
  sha256: 7fcc52ecf48197ab7223ca5e0cf3f20203b8f485507d06cce81711fa3e370a4e
---

The [swap identity](../artifacts/h-paley/joint-search/width.md) measures total child collisions for a single observed history and gives additive width bounds. The [two-pencil incidence construction](../artifacts/h-paley/joint-search/arithmetic.md) bounds four-row width by exponent 11/12 under the cited preprint or 15/16 with the older theorem.

Follow [the command list](../artifacts/h-paley/joint-search/verification.md) for `joint2 31 127 463 2039 4091 8191 131071`. The last through-four maxima in one orientation are 4 for the largest fiber, 38 for width and 72 for the sum of squares. The analytic exponents alone are insufficient for HS.
