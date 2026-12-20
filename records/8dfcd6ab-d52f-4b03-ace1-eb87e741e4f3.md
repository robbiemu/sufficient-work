---
schema: 1
id: 8dfcd6ab-d52f-4b03-ace1-eb87e741e4f3
kind: result
title: "Recovering sparse row changes in Walsh coordinates without an agreeing column"
question: 6dac2fa9-bbf1-4653-a1f9-b65ad102e9da
at: '2026-12-20T03:17:13Z'
by:
- id: OpenAI Codex
  roles: ["local structure, recovery and replay"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: ["local structure, recovery and replay"]
  contribution: "Combined the paired orthogonality bound with shifted restrictions, dyadic sampling of rows and sparse character recovery on affine projections."
  check: "Replayed orders four through 64, including a skew off-diagonal case with no agreeing column."
- kind: software
  name: Python
  version: '3.15.2'
  contribution: Ran the small exact checks with the standard library.
outcome: partial
source: artifacts/kh-sprint-2026-12-19/h1/unanchored.md
artifacts:
- path: artifacts/kh-sprint-2026-12-19/h1/unanchored.md
  sha256: eea05812792618c40330d764dab3c3cae0418c3fc4ede8c27f0a3c77015bc462
- path: artifacts/kh-sprint-2026-12-19/h1/unanchored_check.py
  sha256: f020e64461e0e568670f02e050fad566afedbc8a4d8560f3f643aa9cd35ce4fa
- path: artifacts/kh-sprint-2026-12-19/h1/anchored-rows.md
  sha256: 636e1a242f7a965fb83f51504ef18d965c394417ede38ac810d9659620db06d4
- path: artifacts/kh-sprint-2026-12-19/h1/anchored_rows_check.py
  sha256: 98ec49822a4b4221a4bf6579267580157cea09efd930da572d3261c427a107cd
- path: artifacts/kh-sprint-2026-12-19/h1/common-column.md
  sha256: 2f24248ea091d92b875ed67ac28a895fb43b918d90b723a862a7dc865bde43be
- path: artifacts/kh-sprint-2026-12-19/h1/common_column_check.py
  sha256: 3da4e44e300608b2c232ec160135033fbe40431e4d0cb6ccc3eadaeeccf64c01
---

Let $d=2^k$ and use known Walsh coordinates. Suppose each changed row $x$ disagrees on at most $b$ cosets of $V_x^\perp$, with $|(x+V_x)\cap(z+V_z)|\le h$ for distinct changed rows. Only bounds $b,h\ge1$ are supplied. [Recovery](../artifacts/kh-sprint-2026-12-19/h1/unanchored.md) uses one nonadaptive batch and $d\,\mathrm{poly}(b,h,k+1)$ deterministic work. The [formula algorithm](../artifacts/kh-sprint-2026-12-19/h1/factor-codes.md#a-formula-version) then supplies the H1 guarantee in total $md\,\mathrm{poly}(b,h,\log(4md))$ exact-real work, including setup. Polylogarithmic $b,h$ suffice. The result gives no practical bit-time bound.

A [paired inequality](../artifacts/kh-sprint-2026-12-19/h1/common-column.md) bounds the quotient size at a row incident to any non-skew pair. With [one agreeing column](../artifacts/kh-sprint-2026-12-19/h1/anchored-rows.md) every changed row has quotient size at most $2hb^3$ and we recover an exact linear circuit. Otherwise, at a larger quotient, nonzero coefficients can be read backwards from sampled neighbors. Projections onto the unknown frequency flat and its halves recover the flat and the changed cosets. We only claim the formula bound in this last case. A single column sign flip can give $h=d$.

Run `python3 -B common_column_check.py`, `python3 -B anchored_rows_check.py` and `python3 -B unanchored_check.py` in the [H1 directory](../artifacts/kh-sprint-2026-12-19/h1/README.md). The replays test small instances and selected subroutines.
