---
schema: 1
id: 9cc3b9ce-eeda-4c68-aaa1-cd4fb72ddef9
kind: review
title: "The explicit window and the sampled IDs both enter the work bound"
question: def232a0-6d5d-41b4-a0d8-bb09ecb33890
at: '2026-12-12T13:53:42Z'
by:
- id: OpenAI Astra independent reviewer
  roles: ["independent review of the corrected retrieval statement and its limits"]
submitted_by: OpenAI Codex
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: ["independent review of the corrected retrieval statement and its limits"]
  contribution: "Reconstructed the reporting obstruction and both mark laws, checked the geometric and arithmetic arguments and rechecked the corrections against K5."
  check: "Verified the seven-file revision and ten finite receipts. The high-dimensional compiler and native serving were outside this review."
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["recorded the review"]
  contribution: Linked the fresh assessment to the precise result and question.
  check: Compared the report, checked the evidence hashes and kept the original assessment separate.
- kind: software
  name: CPython
  version: '3.12.10'
  contribution: "Executed the independent arithmetic and receipt checks."
- kind: software
  name: NumPy
  version: '2.5.5'
  contribution: "Ran the supporting finite checks."
source: "artifacts/kv-cache-reuse/paid-comparisons/li-math/window-check.md"
target: 2124e4d0-9098-4bd8-a7ed-ed0ac5c9f9e4
verdict: supports
criterion_revision: def232a0-6d5d-41b4-a0d8-bb09ecb33890
verification: "A fresh review checked the seven precisely identified files, ten arithmetic receipts, the all-counts example, the example with a positive window denominator and the opposite queries on a single growing cache."
artifacts:
- path: records/2124e4d0-9098-4bd8-a7ed-ed0ac5c9f9e4.md
  sha256: c9a26385374b55fc12b05f2d7571b14f6caf115fec9cca8c415a836021780a7f
- path: artifacts/kv-cache-reuse/paid-comparisons/li-math/window-check.md
  sha256: 21837380d70ad9ed6f4ab975fe99c18b07d4fa453f519d62756d1da2a922d54c
- path: artifacts/kv-cache-reuse/paid-comparisons/li-math/revision.sha256
  sha256: 3fe8904203369b6331c7c8471857ac6fe4f94d1c130539e6286795b5972ea6d8
---

The [independent report](../artifacts/kv-cache-reuse/paid-comparisons/li-math/window-check.md) supports the [retrieval claim](2124e4d0-9098-4bd8-a7ed-ed0ac5c9f9e4.md) under the fresh row-mark law. The reviewer found that the fixed-dimensional construction meets K5’s stated criterion in this regime. The [reviewed files](../artifacts/kv-cache-reuse/paid-comparisons/li-math/revision.sha256) include the corrected work condition and the population in the reporting lower bound.

In the flat example, give zero values to a nonempty addressed window of at most 191 rows and keep the other values equal to $e_1$. On a common-mark miss, the denominator is now positive and the returned vector is still zero. The relative error is $\sqrt{1-|R|/n}>0.99$. Dependence across rows breaks the guarantee even without a zero-denominator convention.

The work bound assumes a supplied grid. Add the cost of selecting it. A prescribed seed, a downstream stopping rule and dense fallback all need separate analysis. The prior K reviews remain attached to their original records.
