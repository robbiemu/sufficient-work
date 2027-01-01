---
schema: 1
id: 3b6c6ee7-9b3c-4bdb-a9dd-b406aaf2f4cf
kind: result
title: A common word and a public average give sufficient linear tests for sharp signing
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T21:09:42Z'
by:
- id: OpenAI Codex
  roles:
  - derived the averaging criterion and transferred it to the signing walk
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
  contribution: Developed the diagonal shift, construction of the public sign changes, coordinate average criterion, energy implication and charged reductions. Combined these with the earlier rounding and response bounds.
  check: Checked the inverse estimates, group bounds, two-coordinate example and the independent implementation.
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles:
  - implementation
  - independent mathematical review
  - independent replay
  contribution: A High context implemented the two examples. Two fresh Max contexts examined the core and transfer arguments separately. A further Max reviewer independently reconstructed the finite algebra.
  check: Checked the same proof revision, the product hypotheses, projection estimates, grid rounding and finite code.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Exact rational fixtures and separate calculations including finite enumeration at orders two and eight.
outcome: partial
source: records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md
artifacts:
- path: artifacts/hs-transcripts/average.md
  sha256: 1ba819abdda0029bc6a858dfe0bf8b687b1a4b7e9cd8168e0b6440444a74154b
- path: artifacts/hs-transcripts/average_check.py
  sha256: b0aeefc62a8d5e0dc6398168cd47e895e7fd55690718c01d252a6fcac49e2e3e
---

With the [averaged response](../artifacts/hs-transcripts/average.md) we ask for one sign word and a short list of responses, with **linear** inequalities given the actual table. Undo the public sign changes and average. One coordinate test then supplies the lower bound on mean motion and an upper bound on excess simultaneously. There is no count or spectral hypothesis on the supplied matrices. The signs make this a discrete problem. Almost all words admit responses on each fixed table. This does not guarantee one affordable deterministic way to find them.

A near-linear probe solution gives the sharp HS probe result at dyadic widths for arbitrary real banks. Charged time also needs cheap forward bounded products. For a spread-out bank in the stated sense, the capped version needs only signs and uses both product orientations to evaluate responses. In probe complexity the zero-weight cases across widths supply the product assumption. The list verifier checks consequences using the measured products, including a quadratic inequality. The linear formulation concerns the requested tuple.

Run `python3 -B artifacts/hs-transcripts/average_check.py`. The [fixture](../artifacts/hs-transcripts/average_check.py) uses zero tolerance, peak four and no cap. The eight-row truncated code violates the correlation requirement. [Reviews and exact results](f6966c77-a57f-41fc-9cf3-a2f795f97691.md).
