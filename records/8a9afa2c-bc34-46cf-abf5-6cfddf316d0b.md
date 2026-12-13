---
schema: 1
id: 8a9afa2c-bc34-46cf-abf5-6cfddf316d0b
kind: result
title: "Packing both readers narrows the SmolLM3 saving and reverses one lifetime comparison"
question: fad9d0fd-f110-4a9d-80b4-366b05eeb7b3
at: '2026-12-12T13:35:41Z'
by:
- id: OpenAI Codex
  roles: ["ran the native comparison and reconciled the returned receipts"]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: ["ran the native comparison and reconciled the returned receipts"]
  contribution: "Applied the delivered four-arm replay to the seven authenticated histories. Checked query tails, full histories and each component of the PG-19 64K reversal."
  check: "Compared both layouts with fixed marks and reached tests, reran the independent packet and lifecycle calculations and kept extra seeds outside the main totals."
- kind: model
  provider: OpenAI
  name: GPT-6.3 Astra
  client: Codex
  version: '6.3'
  roles: ["independent audit of the split comparison"]
  contribution: "Wrote an independent packet builder and ledger, reconstructed every split publication, checked 17 live receipts and identified the 64K reversal."
  check: "Independently priced the archived decisions and checked the dense exit at PG-19 64K offset 230. The integration replay checks the complete panel."
- kind: software
  name: CPython
  version: '3.12.10'
  contribution: Ran the independent checks.
- kind: software
  name: NumPy
  version: '2.5.5'
  contribution: Read the archived original words and checked the arithmetic.
- kind: software
  name: zlib
  version: '1.3.1'
  contribution: Encoded the native split headers on the replay host.
source: "artifacts/kv-cache-reuse/paid-comparisons/packing.md"
outcome: computation
artifacts:
- path: artifacts/kv-cache-reuse/paid-comparisons/packing.md
  sha256: 9911854772c89b05fbc797c63711393d775fca48b1600028c839946acd7dfd42
- path: artifacts/kv-cache-reuse/paid-comparisons/split-audit/review.md
  sha256: 997f3d891f8854fc4134ea39b76fbfb66f326c76b701e2a4d474c970fe6e53e8
- path: artifacts/kv-cache-reuse/paid-comparisons/split-audit/native_ledger.py
  sha256: 63104e62250f4597a2fc50042d3ce75de366335564b00827e1b92d915350e090
- path: artifacts/kv-cache-reuse/paid-comparisons/split-audit/native_packets.py
  sha256: d3e5fc0eb663146c07bed7eddcbf722d446c2fa0d71bc3d691ffbb4f139d70b8
- path: artifacts/kv-cache-reuse/paid-comparisons/split-audit/tables.py
  sha256: 9c57a27061e0c083f2fdf19282473ba0b17efc3c6c56c497ef0333217d05195a
- path: artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/split_pack_walk.py
  sha256: 8ff1c79299ba32dbafb21d507064c95e29cebcedb7061e46d9cedfebe8635d63
- path: artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/split_packed.py
  sha256: 7ca88da2ef15af82eef27539339fed955a4680113a41964bf229366e520ec3f9
- path: artifacts/kv-cache-reuse/paid-comparisons/fallback.svg
  sha256: 48578d012d06972700bf53f0ffeaad4dde9391566f3e7f6ed899a0837240a540
- path: artifacts/kv-cache-reuse/paid-comparisons/split-audit/plot.py
  sha256: 98e4964436ff7de34aab12cdfc9ed112512075f421f16ca1205f16057b31df25
---

The [review](https://github.com/robbiemu/sufficient-work/pull/18#issuecomment-7643883940) asked how much of the 16K saving would survive if split could also compress its first pass. The [driver](../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/split_pack_walk.py) now has a [native replay](../artifacts/kv-cache-reuse/paid-comparisons/packing.md). It uses the same layer-17 BF16 inputs, completed marks, reached thresholds and four-head output contract as the [earlier study](../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/short.md).

Across six separate histories the packed shared-mark reader costs 5,238,918,272 B against packed split at 5,347,993,216 B, saving 2.04% with fused writers. A single writer carried through three lengths costs 2,571,432,832 B against 2,703,378,432 B, saving 4.88%. All nine 384-call windows have lower reader p95. The 16K leads shrink to 11,264, 18,688 and 22,400 B. With two extra seed schedules on the same inputs, the thinnest lead is 1,152 B.

PG-19 at 64K has a 14,848 B p95 saving but a 2,696,576 B lifetime loss. One dense exit consumes 7,638,016 B of the 8,987,904 B saved on the other calls. The remaining 1,349,888 B falls short of the writer premium.

## Scope and checks

Run the [replay and verification commands](../artifacts/kv-cache-reuse/paid-comparisons/REPRODUCE.md) with the original captures and the frozen schedules. The [independent ledger](../artifacts/kv-cache-reuse/paid-comparisons/split-audit/review.md) checks the physical layouts, staging and publication assumptions. Split receives the reached grid and marks for free. The measured figures count backing transfers. This control isolates packing on previously studied inputs. K4f’s comparison with a separately acting full-key scan is tested on [Qwen](34daf4c0-05e2-4d38-ab29-97966e8a3a0a.md).
