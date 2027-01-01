---
schema: 1
id: "5dace9d4-df82-41a7-b71e-cb41af1ef3c0"
kind: review
title: "Checking the output and parity tradeoff and the integer height reduction"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2027-01-01T00:23:43Z'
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
  contribution: "Checked the scope of the result against the supplied-table model and compared the evidence with the independent review."
  check: "The readout is linear on the full response to a given word. Its choices must be valid over private completions. There is no general mask lower bound here."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: [independent verification]
  contribution: "Checked the Gram identity, disjoint-minor reduction, probability conditioning and the explicit storage construction at the other end of the bound."
  check: "The readout is linear on the full response to a given word. Its choices must be valid over private completions. There is no general mask lower bound here."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: "Verified small support sets, integer reductions and exhaustive recovery using independent column signs."
target: 516b0472-4a8c-495a-b7a2-9df8471c47f1
verdict: supports
criterion_revision: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
verification: "Checked the Gram identity, disjoint-minor reduction, probability conditioning and the explicit storage construction at the other end of the bound."
source: records/516b0472-4a8c-495a-b7a2-9df8471c47f1.md
---

At base 20a8407d, independent GPT-6.3 Astra review checked the [result](516b0472-4a8c-495a-b7a2-9df8471c47f1.md) under its stated assumptions. The review at 8edc8794 checked the sampling loss after discarding exceptional sites. It independently enumerated the support example for $n=4,8,12,16$. At eight the four support masks 0x0f, 0x78, 0x50, 0xaf each occurred 256 times. All 65,536 combinations of words and slot signs worked with $B=2,n=4,p=h=2,D=8$. The text makes the dyadic, polynomial budget in that example explicit.

For an exact check of the height argument use $Q=aa^\top+bb^\top+cc^\top$, $a=(1/2,2,0,\dots)$, $b=e_2/3$ with zero-based indices, $c=(1,\dots,8)$. Rows $(0,3)$ and columns $(1,4)$ give determinant 20. The remaining diagonal error is $1/9$ at 2. On $(5,6,7)$ subtracting even multiples of column 1 reduces $(10^{100}+1)c$ to $(6,7,8)$. The proof uses the restricted range of a positive semidefinite matrix and does not assume an inverse of the whole Gram.
