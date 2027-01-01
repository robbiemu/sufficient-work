---
schema: 1
id: dbdca4ed-f081-4621-8abb-ba0d4f097ae1
kind: result
title: "One sum of positive parts suffices for a whole block, and one free sign can encode exact sums"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-31T18:42:14Z'
by:
- id: OpenAI Codex
  roles: [research design, synthesis]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [research design, synthesis]
  contribution: "Derived the one-free-sign lower bound, exact-sum equivalence and factor-two endpoint and wrote the replay."
  check: "Separate reviewers checked the sufficient algorithm and the converse on one free sign."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [mathematical development]
  contribution: "Developed the constructive reduction to committing one block under a public positive-part bound, with interpolation, integer and walk accounting."
  check: "Separate reviewers checked the sufficient algorithm and the converse on one free sign."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Verified small Walsh lifts and integer inputs."
outcome: partial
source: records/07987563-9450-40fa-8c74-992329f1aaf8.md
artifacts:
- path: artifacts/hs-safe/construct.md
  sha256: f5e1f3d44d61a348ab0749148734a4944c3fc029540df6e688c35a05953828af
- path: artifacts/hs-safe/single.md
  sha256: 8a85a735ff7aafca9e4f6505fff728eff00d8c7811cc52cf5225078eeee70433
- path: artifacts/hs-safe/single.py
  sha256: 1c76af2b2781cb2940dfe0a62f0a51a15b22a27e3ba0a4b1f59b8abdcd6eea64
---

[The sufficient operation](../artifacts/hs-safe/construct.md) takes a bank of bounded integer vectors with a negative constant offset and one common set of free signs. The fair-sign expected sum of positive parts is promised at most $nd^4$. Giving any common word of cost at most $(1+L^{-6})nd^4$ with the stated setup and time would suffice for sharp HS. The proof commits disjoint blocks.

[With one label and one free sign](../artifacts/hs-safe/single.md) even a fixed factor $1\le c<2$ is equivalent in near-linear probes to exact row sums. Either sign works at two. This lower direction uses general promised instances. The obstruction has not been shown to occur on the generated walk.

[Investigation and sources](07987563-9450-40fa-8c74-992329f1aaf8.md) · [Independent review](4b3738ac-ea45-448e-89fa-91f8e8e22369.md)
