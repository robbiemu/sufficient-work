---
schema: 1
id: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
kind: question
title: "Can we certify the attention mass of unopened index regions?"
parent: 6ff60e91-f7a4-4257-ba96-5232ea94e392
at: '2026-11-30T16:55:40Z'
by:
- id: robbiemu
  roles: [selected the index-region research direction]
- id: OpenAI Codex
  roles: [formulated the question and its replay criterion]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [question design]
  contribution: Scoped region certificates, the group stopping rule, and the byte comparison.
  check: Compared the criterion with the published candidate-index question and the existing key-scan protocol.
criterion: >-
  For an append-only grouped-query KV cache, give an index whose disjoint
  unopened regions have sound attention-mass bounds for every head in
  a shared group. Certify a stated missed-mass fraction or complete an
  exact scan. On the pinned decoder traces, charge index reads, visited
  keys, refinements, and fallbacks, and compare p95 key-side bytes against
  a full BF16 key scan. Report index space and append work separately.
source: https://arxiv.org/html/2610.24991v1#S7
---

Li asks for a sublinear candidate index that can certify the attention
mass it misses. Here the index may leave an entire region unopened
when its mass bound is sufficient. Count the region records used to
make that decision. An asymptotic sublinear claim also needs an argument
in context length. [Li, §7](https://arxiv.org/html/2610.24991v1#S7)

For each head, let $Z$ be the mass of the retained keys and $U$ the
sum of upper bounds on the mass of a disjoint cover of unopened keys.
The omitted mass fraction is at most $U/(Z+U)$. A 0.025 cap on this
fraction is sufficient for the 0.05 normalized output tolerance with
renormalized exact retained values and a global value-norm bound.
Treat numerical error and any value approximation as part of the
output certificate. [Frozen decoder protocol](655f7c95-d8c8-4345-ba06-c03bf711e926.md)

The whole-page ambiguity result applies to the tested chronological
key extrema. An index can change the grouping or retain additional
key geometry. The byte comparison should measure whether the new
information repays the reads needed to obtain it. [Key-box lower bound](70ddf397-70d8-48da-8f66-9c54d2867a22.md)

RefineKV also leaves open how to bound deviations within a region
more tightly at low cost. Its geometry bounds individual logits.
An index can also bound the region's total mass directly, for
example with stored log-sum-exp profiles. The replay compares both
sources of mass bounds against true regional masses.
[RefineKV, §7](https://arxiv.org/html/2611.28171v1#S7)
