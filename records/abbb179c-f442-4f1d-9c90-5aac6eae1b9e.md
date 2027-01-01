---
schema: 1
id: abbb179c-f442-4f1d-9c90-5aac6eae1b9e
kind: result
title: Two exceptional tournaments govern the fifth Paley parity
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T07:33:32.331992Z'
by:
- id: OpenAI Codex
  roles:
  - research synthesis
  - proof
  - verification
ai_use: used
tools:
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6
  version: null
  roles:
  - research synthesis
  - proof
  - verification
  contribution: Compared the common-action calculation to the chord proof and retained
    the exact lower-count example.
  check: Replayed both scripts including the corrected distinction between two cells
    at 31.
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6.3 Astra
  version: '6.3'
  roles:
  - mathematical research
  - independent derivation
  contribution: Derived the new fifth-row laws and the fixed-anchor realization argument.
  check: Checked the interval matrices, tournament masks and explicit panel examples.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Evaluated the exact finite fixtures and independent checks.
outcome: partial
source: artifacts/h-paley/parity/five.md
artifacts:
- path: artifacts/h-paley/parity/five.md
  sha256: 65a2119dd89fb55dd179bb1bd84af74aa95b68f196b9bfb9d5697e5b6959d994
- path: artifacts/h-paley/parity/fifth.md
  sha256: 04d4d64a96848408c9172f4b071308bc748437e1aceef70f4f059fa673f1a031
- path: artifacts/h-paley/parity/five.py
  sha256: 3ea8b8a84634bcd4f703307c3e8ef83e68bbabc12d65442bedef86d7d36f0501
- path: artifacts/h-paley/parity/five-panels.py
  sha256: cf7cbad378180c84a8daf393892b778829a38b14ea612900d1b32d3a34bffccc
---

The [classification](../artifacts/h-paley/parity/five.md) has two types, the transitive tournament and a directed triangle between two singletons with the specified closing edge. The fifth parity is then forced by the order and triple bits. A balanced panel of either type requires $64\mid q+1$. At 3167 another type has 99 in every cell. At 131 the same four anchors and two extensions have identical exact lower counts and final counts 5 and 4.

The [chord proof](../artifacts/h-paley/parity/fifth.md) gives an alternative argument for the transitive case. The converse concerns sufficiently large fields at fixed binary precision. In `artifacts/h-paley/parity` run `python3 -B five.py` and `python3 -B five-panels.py`. Both laws and the 131 example are tested.
