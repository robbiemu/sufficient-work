---
schema: 1
id: f075e6ee-fa09-419b-8feb-cfa1fcc7cc8c
kind: attempt
title: Who proposed the Paley questions and what would advance HS?
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-29T13:18:41Z'
by:
- id: robbiemu
  roles:
  - chose the Hadamard directions and posed the identification growth questions
  - relayed the joint search strategy and supplied the two ChatGPT investigations
- id: OpenAI Codex
  roles:
  - traced the questions to the results and their original reviews
  - summarized the remaining proof obligations
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [research synthesis, attribution correction]
  contribution: OpenAI Codex compared the discussion with the sprint records and linked each credit correction to the evidence previously reviewed.
  check: Checked the supplied PDF and archive digests against both verification logs. The original reviews remain attached to their original targets.
- kind: model
  provider: OpenAI
  name: GPT-6.3 Pro
  client: ChatGPT
  version: '6.3'
  roles: [prior mathematical analysis, computational evidence]
  contribution: robbiemu supplied the rigidity and parity reports and companion checks, identifying ChatGPT 6.3 Pro as the source.
  check: The linked audits delimit which counting, parity and finite claims were checked. The wider claims of the rigidity report are outside this attempt.
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [record mapping, independent attribution review]
  contribution: OpenAI Codex used a Medium context to map the questions to the results and a fresh Max context to audit the corrections.
  check: The review checked all twelve original targets and 84 artifact references. It prompted clearer credit for the side discussion and the separate 70-subset proposal. It did not repeat the proof reviews.
phase: paused
source: docs/hadamard-parity.md
---

## How the question changed

[HS](6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for one deterministic sign mask for any supplied Hadamard, charging setup and access. The [latest checkpoint](../docs/hadamard-parity.md) treats a marked prime Paley template with hidden row and column orders. That promise leaves general HS open.

**robbiemu** brought back two [deferred readings](../docs/hadamard-follow-up.md), Eriksson on Golay cancellation for small banks and John Colvin on Hadamard cores for H1c and edit concentration. The question about tables and lattices led to the [odd-vector test](../artifacts/h-geometry/box.md). robbiemu then asked to use the paper's theorem conditionally and investigate [the circulant itself](../docs/hadamard-circulant.md) for HS and H2. The Paley results use the exact supplied word independently of that premise.

For a prime $q\equiv3\bmod4$ and order $d=q+1$, consider sizes $4\le k\le q$. Call $k$ identifying if the full histogram of every ordered panel of $k$ distinct finite rows determines its labels up to translation and multiplication by a nonzero square. The threshold is the least such $k$, when it exists. Let $\rho$ be the largest extension list after the three triple tests with three anchors. robbiemu prioritized completing **order 128** to compare with 32, and suggested the [Spark comparison](../artifacts/h-paley/timing.md), which timed a CPU sample. The growth questions concern the [indexed exact-real decoder](../artifacts/h-paley/batch.md) with a known sufficient identifying size.

1. **What would logarithmic growth buy?** robbiemu asked which algorithms this would make possible. The [batch decoder](../artifacts/h-paley/batch.md) allows a sufficiently small multiple of $\log q$ if $\rho$ is bounded.
2. **Could $k$ grow like $\log\log q$?** robbiemu proposed this slower scale. It suffices with polylogarithmic $\rho$. The proved $\log\log q$ factor in the [first-list lower bound](../artifacts/h-paley/parity/classes.md) concerns lists after **two** anchors. It settles neither growth question.
3. **What structure could keep $k$ constant?** robbiemu asked for a dimension-independent explanation. The [independent-edge heuristic for single swaps](../artifacts/h-paley/growth.md) concerns triple counts and gives no bound for full panels. The sharp full thresholds at orders [32, 128 and 8192](../docs/hadamard-paley.md), [131072](../artifacts/h-paley/joint-search/seven.md) and [524288](../artifacts/h-paley/parity/identification.md) are 8, 8, 7, 7 and 7. Even eight can fail at [core 463](../artifacts/h-paley/mersenne.md).

robbiemu shared a side discussion comparing exact reconstruction, list reconstruction, robust signing and direct adaptive signing. The sprint took up robbiemu’s priority of pursuing Paley first and the proposal to bound **joint cost**. The [swap identity](../artifacts/h-paley/joint-search/width.md) links branching to disagreements at one observed history. Separate universal constants for $k$ and $\rho$ would be stronger than needed.

## Inputs and subsequent work

* **ChatGPT 6.3 Pro, rigidity.** robbiemu supplied the [report and checks identified here](../artifacts/h-paley/joint-search/verification.md#supplied-evidence). The report contributed the fourth Walsh coefficient and the companion checks supplied comparison fibers. The separated fourth-moment argument in Sections 5–6 motivated the [history-specific argument](../artifacts/h-paley/joint-search/residual.md). The report's broader geometric, density and RH claims are outside the decoding argument.
* **Follow-up in discussion.** After the 16447 example, robbiemu relayed the proposed Möbius symmetry, two degree-three parameters and the change from 16 moving invariants to **all 70** four-point subsets. This contribution arrived separately from the rigidity files. The [repository checks](../artifacts/h-paley/joint-search/whole.md) verify those relationships and exhibit a failure of level-one exclusion at 34231. The aggregate estimate remains open.
* **ChatGPT 6.3 Pro, parity.** robbiemu raised the **16 versus 32** question and supplied the [parity note and verifier](../artifacts/h-paley/parity/verification.md). Pro gave the tournament law for $q\equiv7\bmod8$ and the five-curve argument. OpenAI Codex and GPT-6.3 Astra checked it, extended the [formula](../artifacts/h-paley/parity/arithmetic.md), gave an independent [chord proof](../artifacts/h-paley/parity/chords.md) and formalized the [conditional word argument](../lean/WalshSigns/PaleyWords.lean). Realizing the common word remains a written step. A balanced quartet forces $32\mid q+1$. Whether exact unsigned degree-four pruning over primes forces balance remains open.

## Credit corrections

The questions and priorities above come from the sprint discussion. The result records distinguish those roles from proof, implementation and review. Each correction preserves the mathematical statement and evidence. Each linked review addresses the earlier version.

| Topic | Corrected credit | Earlier result | Review of earlier result |
|---|---|---|---|
| Golay cancellation | [b2d5cf66](b2d5cf66-3583-45ce-acd0-065184d2c32e.md) | [824f3640](824f3640-84ef-405b-8146-6acf3f0a6be5.md) | [61829867](61829867-bba3-4c17-bb72-bce3e249a8ff.md) |
| Hadamard cores | [7a9b166a](7a9b166a-9d87-4198-9b88-9e40fab7ec6b.md) | [40953aa6](40953aa6-f393-42ba-94c1-013de8f7f030.md) | [f117a2cf](f117a2cf-df27-4ed1-b47b-2753c59c1250.md) |
| Tables and lattices | [7471c1e1](7471c1e1-72ae-4d80-bfbf-4f52e6a0e308.md) | [2deedb27](2deedb27-c791-47ae-9582-559b35f1c7b5.md) | [a681a9be](a681a9be-2857-4588-b6bf-c23a0f8913ef.md) |
| Conditional circulant | [3f069106](3f069106-d763-4b1d-88ad-9aa0b11c7fb9.md) | [26b5e4a9](26b5e4a9-ad7c-4da3-b91c-06b49c22da29.md) | [0cb44f61](0cb44f61-96d0-4981-bc35-b0bd87e61eec.md) |
| The eighth row | [5a862738](5a862738-78ca-4083-be1e-8cc6e8c99fe2.md) | [39e02f56](39e02f56-7094-4cce-ae0a-4003ab87caf1.md) | [f563b30b](f563b30b-f289-4cc2-8dd5-cae988ebff13.md) |
| CPU comparison | [e913434b](e913434b-f77f-4be2-8d98-411a64a51d9b.md) | [08465113](08465113-c11f-4c42-9a1c-028a4d1341ae.md) | [479fa81e](479fa81e-e9b0-4136-b9e0-4975192d0d31.md) |
| Growth and cost | [d1cbe106](d1cbe106-7f3c-444f-886a-a4d1cdbfa2df.md) | [ab0fd666](ab0fd666-1267-4b91-83bf-03a8bed289db.md) | [311ebc64](311ebc64-cf4f-4990-be11-4f0445682d64.md) |
| A possible constant | [685208bd](685208bd-e5c0-4944-a570-cdf427990ecf.md) | [a18d2d83](a18d2d83-7a64-4bab-a792-b8f25a2cc11f.md) | [bd83bc58](bd83bc58-4139-40df-8b89-145787a844b8.md) |
| Joint search cost | [f08b8342](f08b8342-1fb4-41da-9fc9-c35bda4d684c.md) | [d8274db7](d8274db7-a8af-4e0b-badc-f4f78dfbd480.md) | [e6128cc8](e6128cc8-af24-4002-a11c-bbfa639b6fb1.md) |
| Rigidity and moments | [8fd2cac3](8fd2cac3-9362-43d9-a068-6b610ec3075a.md) | [db57c4df](db57c4df-f147-45d6-9be9-5b8fa37edb25.md) | [10fe1716](10fe1716-0f0f-4a42-93a5-aa9844ed385e.md) |
| All 70 invariants | [9a4f38cd](9a4f38cd-e6ad-43c3-9df1-09d174018e19.md) | [a5da751d](a5da751d-f82d-41ba-8688-c1570a0d827a.md) | [2cea90e2](2cea90e2-a4d8-489d-9e49-5ec15821a16e.md) |
| The extra factor of two | [e6e96a6d](e6e96a6d-a4ab-47a3-94ea-6face2d5a333.md) | [270d9374](270d9374-ac40-46a3-87b6-8b599893bc86.md) | [02006a3c](02006a3c-a55e-4cab-a7fa-881a913254b6.md) |

## Next check

Two obligations remain even for the marked family. Establish identification uniformly on a stated family, including pairs with [no aligned triple](../artifacts/h-paley/parity/identification.md#no-triple-aligns), and control work on competing prefixes. For the latter start with the [cyclic witness sum](../artifacts/h-paley/parity/cyclic.md#how-to-measure-it) $R_2=\sum w(w-1)$ at seven rows. At eight also control $R_3=\sum w(w-1)(w-2)$. A near-linear estimate per relevant level suffices. At [31](../artifacts/h-paley/parity/supported.md#what-the-filter-removes) two witnesses pass separately and fail together. This is a test for any argument treating individual witnesses as a joint collision.
