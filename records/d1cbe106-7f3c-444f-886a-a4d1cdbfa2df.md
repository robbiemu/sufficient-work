---
schema: 1
id: d1cbe106-7f3c-444f-886a-a4d1cdbfa2df
kind: result
title: Checking many Paley labelings together by Chinese remaindering
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T13:16:58.272272Z'
by:
- id: robbiemu
  roles:
  - asked what logarithmic growth of the identifying row count would permit
  - then asked whether the count grows double-logarithmically
- id: OpenAI Codex
  roles:
  - proof
  - algorithm design
  - implementation
ai_use: used
tools:
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6
  version: null
  roles:
  - proof
  - algorithm design
  - implementation
  contribution: Designed the triple lookup, candidate enumeration and cofactor encoding
    of full histograms. Combined them with the deterministic completion theorem.
  check: Verified all permutations of small triple indices, both signs of the first
    pair, exact histogram decisions and the candidate generation and decoding costs.
- kind: model
  provider: OpenAI
  client: Codex
  name: GPT-6.3 Astra
  version: '6.3'
  roles:
  - experiments
  contribution: A High context supplied the local multiplicities for the bound on
    surviving prefixes.
  check: Computed the sharp list sizes independently with anchor pairs and with pairs
    of disputed labels.
- kind: software
  name: Python
  version: 3.15.2
  contribution: Evaluated the exact finite fixtures and independent checks.
- kind: software
  name: Apple clang
  version: 21.0.0
  contribution: Built the single-process C++17 enumeration and checks.
outcome: partial
source: artifacts/h-paley/batch.md
artifacts:
- path: artifacts/h-paley/batch.md
  sha256: 9afaf6320a1e995c8b0652fe5880def183c716bd6ff6c77c64a772e458197a51
- path: artifacts/h-paley/batch.py
  sha256: 331ad4243cfee7b838b00e31ab7ddbd924c96624a9380c0fea65afb4380ab977
- path: artifacts/h-paley/decoder.md
  sha256: 71a53a1d67a5b16d9da21a14b092997f9ced0f2f52103bf51a56d53c3454b7e5
- path: artifacts/h-paley/decode.py
  sha256: 18301c2fdbaa29314eac65c2e7d4b15aeb6adceffaf8291f9ad4af98fbc7765e
- path: artifacts/h-paley/local-counts.md
  sha256: 8d9b8be93248c29a2bff684549c48e42c0450e26da10cda49489e1b806be3c8a
- path: artifacts/h-paley/local_counts.cpp
  sha256: cbc0171a0140a4a49b39e0157b9e9515cbe4826e6c895c254d73773deca0b1d8
- path: artifacts/h-paley/completion.md
  sha256: a2f6dc75a410f297953f45f9d5d92551ac271582fad6cb7b5c3e09fbec10c25e
- path: artifacts/h-paley/rigidity.py
  sha256: c4f45c049d003866c754706c8618e950026bfe3a9ef05a7303ab94b7239ba43e
- path: drafts/shared-signs-from-a-table-or-circuit-v3.tex
  sha256: f4f875ef92cde53ddbb83a55f3c384e49a82c5221ec14fafd92e760e50100829
supersedes: ab0fd666-1267-4b91-83bf-03a8bed289db
---

**Credit correction.** robbiemu asked what $O(\log q)$ identifying rows would allow, then suggested $O(\log\log q)$ as a possible growth law. The [earlier result](ab0fd666-1267-4b91-83bf-03a8bed289db.md) and its [review](311ebc64-cf4f-4990-be11-4f0445682d64.md) retain their original IDs. The mathematical claims and evidence are unchanged.

For a known exact Paley core of prime size $q\equiv3\bmod4$ with marked border, the [first triple lists](../artifacts/h-paley/decoder.md) have length $\widetilde O(\sqrt q)$. A [batch comparison](../artifacts/h-paley/batch.md) of $M$ candidate panels of length $k$ checks their complete histograms in $\widetilde O(q+M2^k)$ indexed exact-real operations for polynomial $M$ and polylogarithmic $k$. It uses one transposed circuit call per panel position, then tests divisibility by separate prime powers.

Consequently a known identifying full-panel size $k=O(\log\log q)$ and a polylogarithmic maximum three-anchor list give the HS guarantee for this family, including setup, arbitrary hidden permutations and sign changes. The two growth hypotheses remain open. Run `python3 -B artifacts/h-paley/batch.py`. Two candidates survive triples in each example. Full patterns leave 1, 2, 2 and 1.
