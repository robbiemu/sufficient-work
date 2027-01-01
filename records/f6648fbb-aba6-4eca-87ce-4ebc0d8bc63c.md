---
schema: 1
id: "f6648fbb-aba6-4eca-87ce-4ebc0d8bc63c"
kind: review
title: "Check the reserved row groups, hidden signs, adaptive stages and single-flat extension"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2027-01-01T03:13:25Z'
by:
- id: OpenAI Codex
  roles: [review synthesis]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [review synthesis]
  contribution: "Compared the independent checks and the proof's access and cost assumptions to the HS criterion."
  check: "The main bounds allow all coordinates of bounded integer transpose products. The single-flat extension has a separate partition condition for any extra forward products. The two-set criterion is only intermediate."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [independent verification]
  contribution: "GPT-6.3 Astra at Max checked both proofs and rechecked flatbatch.md after disjunction wording was clarified. Independently rederived the concentration lemma, exercised 4,550 parameter tuples and tested 16 order-256 completions and an order-512 switch. Replayed nonadaptive.md giving 32 8 320 16 and after.md giving 12 352 8192 and 12 2420 50432."
  check: "The main bounds allow all coordinates of bounded integer transpose products. The single-flat extension has a separate partition condition for any extra forward products. The two-set criterion is only intermediate."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Replayed both product counts and tested nested completions, parameter calculations, and a switch invisible to entire vector replies."
target: 07001f11-dc12-454c-99a1-7f747c090dab
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "GPT-6.3 Astra at Max checked both proofs and rechecked flatbatch.md after disjunction wording was clarified. Independently rederived the concentration lemma, exercised 4,550 parameter tuples and tested 16 order-256 completions and an order-512 switch. Replayed nonadaptive.md giving 32 8 320 16 and after.md giving 12 352 8192 and 12 2420 50432."
source: records/07001f11-dc12-454c-99a1-7f747c090dab.md
---

At worktree base 20a8407d independent GPT-6.3 Astra review checked the [result](07001f11-dc12-454c-99a1-7f747c090dab.md) at the linked evidence revisions. Row-group reserves and parity are maintained inside genuine sign Hadamards. In the single-flat case the product constraints are canceled for every output site. The partition version of the forward extension drops the early whole-line step. The matching upper is in product count even for ternary inputs. Charging $n$ per request gives a matching total bound for the bounded-integer algorithm with packed arithmetic.

`awk '/^~~~sh/{p=1;next}/^~~~/{p=0}p' artifacts/hs-heavy/nonadaptive.md | sh -e` printed `32 8 320 16`. Supplementary checks included an order-512 switch from Walsh flipping entries with $i\bmod16\ge12,\ 352\le j<368,\ j\bmod4=3$. The 512 changes leave transpose products on Walsh rows 323 and 337 and the forward product on $\lfloor j/16\rfloor$ unchanged. With the changed twelfth row on that block and ones outside, the isolated inner peak doubles from 8 to 16. These are algebra checks, below the theorem's asymptotic sizes.
