---
schema: 1
at: "2026-12-08T15:11:30Z"
ai_use: used
id: 54dcc7a7-aed2-479e-ad0b-4dcc7b4c732c
question: 4a3f1fea-5093-48ff-9bec-50b9d2affce3
title: "Independent finite-field, native-word and publication audit"
source: artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/review.md
kind: "review"
target: "d2a0f31e-4d3d-4896-b60c-86c6d1c30146"
criterion_revision: "4a3f1fea-5093-48ff-9bec-50b9d2affce3"
verdict: "reproduced"
verification: "Independent field arithmetic and tails, exact BF16 and MPFR word and omission reconstruction, and replayed publication ledger."
by:
- id: OpenAI Codex
  roles:
  - "reviewed the finite dither seed and accurate missed-heavy bound in a fresh context"
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.2 Astra
  client: Codex
  version: '6.2'
  roles:
  - "reviewed the finite dither seed and accurate missed-heavy bound in a fresh context"
  contribution: "Proved the moment identity, independently rebuilt digits over Boolean subsets, verified original BF16 exact-word arithmetic and checked lifecycle and seed boundaries."
  check: "Reproduced all 8,372,224 field digits and eight issued words. Verified the five cold omitted heavy IDs, the full-grid error ceilings and the positive-probability bad-seed boundary."
artifacts:
- path: artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/verified.json
  sha256: 508840a0deff12445338ea193223f543de1c28fdaadf57cbe79a082a84e64d75
- path: artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/finite-field.json
  sha256: a8f038c61426a6120bc72c43de1f230422c2e5aadb37796f03ee4f8ddf75645a
- path: artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/cost.json
  sha256: a3e2030ad213b5bb88ed3d47a57461e3a4a3b19ef95bd8017b967d409f343096
- path: artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/seed-boundary.json
  sha256: f15ae26c3b15907e5ddb4bab247dc61603598f2a039d857036fe8ab277bdfed9
---

The fixed-policy information-theoretic claim holds under 384 independent seed bits and the original ideal marks. The predeclared replay spends no distinct row-tape transfers. A restarted writer must load the seed from the previous descriptor or another available input. The exact two-call lifecycle still gives a 5,681,664 B excess against split even with the optimistic fused raw backing. [Independent review](../artifacts/kv-cache-reuse/rolling-pilots/regional-hull/review/finite-dither/review.md)
