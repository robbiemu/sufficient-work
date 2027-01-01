---
schema: 1
id: d7f4dfdc-1cbb-4faf-9272-bd4f5f62dfd3
kind: result
title: Sharp seven-row Paley identification at order 131072
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T03:46:10.291282Z'
by:
- id: OpenAI Codex
  roles:
  - search design
  - implementation
  - synthesis
ai_use: used
tools:
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6
  version: null
  roles:
  - search design
  - implementation
  - synthesis
  contribution: Separated the aligned cases, joined four-row profiles on a rarest
    triple and checked the threshold and boundaries.
  check: Compared all bucket subtotals with an alternate search and the six-row witness
    with direct block counts.
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6.3 Astra
  version: '6.3'
  roles:
  - implementation
  - experiments
  contribution: Astra implemented the three-fixed-label search and triple-only list
    census.
  check: Checked that paired labels produce three times the triangle count and verified
    the witnesses by intersections.
- kind: software
  name: Apple clang
  version: 21.0.0
  contribution: Built the single-process C++17 enumeration and checks.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Evaluated the exact finite fixtures and independent checks.
outcome: computation
source: artifacts/h-paley/joint-search/seven.md
artifacts:
- path: artifacts/h-paley/joint-search/seven.md
  sha256: 2eb811a149a975c424f65cb4b93f7c11210ad42c8cc28039ad44127e8037b542
- path: artifacts/h-paley/joint-search/aligned3.cpp
  sha256: b536c2dcc4845f5d2fa57c2cba468e6ed1bf190d78cf87f9c04eb1a11f636787
- path: artifacts/h-paley/joint-search/panels.cpp
  sha256: 6a580021aa9e695bc84e48aecd0481e77887a0ed5853e3ea256756de12c57027
- path: artifacts/h-paley/joint-search/rho.cpp
  sha256: 840163a363ac444d16edf8f50ac0946cb4816def80f001551ec8e94161769091
---

For a marked exact Paley core of size 131071, the [two exhaustive searches](../artifacts/h-paley/joint-search/seven.md) show that seven observed rows identify themselves up to square-affine symmetry using counts through order four. Six can fail even with full histograms. The [three-anchor census](../artifacts/h-paley/joint-search/ties.md) also extends the triple-only list maximum to 524287.

Run `aligned3 131071` and `panels 131071` as described in [verification](../artifacts/h-paley/joint-search/verification.md). In the first search no increasing pair extends to six. In the second 49 six-position matches yield no seventh. This does not give a uniform threshold or settle the 524287 identification case.
