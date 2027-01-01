---
schema: 1
id: a74cfc42-da3f-4e5f-bd4a-eb80ba3d14b3
kind: result
title: What choosing one of two prescribed masks costs at different precisions
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T20:41:46Z'
by:
- id: OpenAI Codex
  roles:
  - derived the precision tradeoff and combined independent copies
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles:
  - proof development
  - synthesis
  contribution: Used all private blocks for simultaneous product certification and an explicit bound on the integer input precision.
  check: Checked the precision change, product depths, a free third mask and the external pair promise.
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles:
  - derivation
  - finite checks
  contribution: A Max agent developed the diagonal construction, the public third mask, the labelled identification reduction and the first finite example.
  check: Two fresh Max reviews covered the original proof and the simultaneous extension respectively, including independent calculations.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Exact finite tests of the comparisons at width 2,048.
outcome: partial
source: records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md
artifacts:
- path: artifacts/hs-transcripts/choice.md
  sha256: 53291872d8de80ff7f6da3a6fce08d25ac14769511e556ebee5ca4fff71ab7f5
---

Suppose one of two supplied masks passes on the actual table. They can differ in just one sign. For [one nearly constant positive real input](../artifacts/hs-transcripts/choice.md), choosing a passing one can force identification. A third public mask passes on the entire constructed family with no probes. The task with arbitrary real input and external pair promise has near-linear probe depth if and only if labelled identification does, across dyadic orders. It takes at least order $D\log^2 D$ on the constructed sequence.

For integer inputs of polynomial magnitude the corresponding equivalence is to **bounded integer products**. The proof retains an inverse-polynomial margin there. This concerns deterministic scalar probes with free computation. The promise may come from outside the transcript. A generator of a short list may have learned enough to choose from it or be able to construct a different mask. This is no lower bound of the same order for unrestricted signing. [Review](2e0d1753-0860-4230-a5cc-1c6e0a4683a5.md).
