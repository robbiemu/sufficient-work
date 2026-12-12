# Manuscripts and Lean coverage

[Proof guides](README.md) · [K proof status](../artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status) · [Older gaps tracked in #19](https://github.com/robbiemu/sufficient-work/issues/19)

This inventory counts tracked source files, including historical editions. The 21 TeX files and 626 Lean files include both shared developments and successive editions. A link below identifies where a proof is checked. The linked proof guides specify which theorems and assumptions the check covers. Experiments and performance claims require their own evidence.

**PR #18 adds one proof manuscript in three versions.** The [current PDF](../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) has an [adjacent verification note](../drafts/certified-attention-from-integer-halfspace-sums-v2.md) and [one Lean development](KVReads/Halfspace.md) for the integer halfspace reader. It checks the strongest current statement, including growing key and query precision. The earlier 3.6% estimate follows for the same reader. The two earlier texts remain part of the record. The [Li retrieval result](../records/c9d1f63d-bf11-484f-8c61-2b18aa0b6910.md) and the relative-count reader have separate written arguments. The fixed-BF16 shared-mark manuscript below concerns a different reader.

The proof obligation follows the active claim and the computation it relies on. For a certified reader, it runs from construction through the charged query to the actual returned words. A proof of a range oracle supplied as an assumption would leave the main algorithm open. Earlier editions of the same algorithm can share the proof of its strongest current bound. A new reader with different assumptions needs a separate argument. Measured claims stay with the replay of their inputs and accounting. See [what this proof covers](KVReads/Halfspace.md#scope-of-the-formalization).

## From manuscripts to checks

| TeX sources, grouped by argument | Verification entry points and scope |
| --- | --- |
| [Walsh signs](../drafts/deterministic-walsh-sign-selection.tex) | [Strict audit](CheckAxioms.lean), [named checks](Verify.lean) and [executable replay](WalshSigns/ExactReplay/Main.lean) |
| [Attention refinement](../drafts/certifying-attention-refinement.tex) | [Manuscript](KVReads/VerifyAttentionRefinement.lean) and the [alternative finite-duality proof](KVReads/VerifyResearchScoreFeatures.lean) cited in the manuscript |
| [RefineKV audit](../drafts/refinekv-rescoring-certificate-audit.tex) | [Rescoring and budget bounds](KVReads/VerifyRefineKV.lean) |
| [Mixed-state rescoring](../drafts/refinekv-mixed-state-rescoring.tex) | [Feedback](KVReads/VerifyFeedback.lean). The later switching result has its own written account below. |
| [Rolling values](../drafts/certified-value-refinement-for-growing-kv-caches.tex), [directed scan](../drafts/certified-value-refinement-for-growing-kv-caches-directed.tex), [directed v2](../drafts/certified-value-refinement-for-growing-kv-caches-directed-v2.tex) | [Value](KVReads/VerifyRollingValue.lean), [directed](KVReads/VerifyRollingDirected.lean) and [snapshot](KVReads/VerifyRollingSnapshot.lean) checks. The first two editions lack adjacent PDFs. Use the [current PDF](../drafts/certified-value-refinement-for-growing-kv-caches-directed-v2.pdf). |
| [Shared marks](../drafts/shared-mark-retrieval-fixed-bf16.tex), [v2](../drafts/shared-mark-retrieval-fixed-bf16-v2.tex), [v3](../drafts/shared-mark-retrieval-fixed-bf16-v3.tex) | [Sampling laws](KVReads/VerifySharedMarks.lean) cover part of the original argument. The [charged audit](KVReads/VerifyChargedBF16Axioms.lean) checks the bounded-envelope reader described in [v3](KVReads/SharedMarks/ChargedFixedBF16-v3.md). The v2 forecast predates completion. |
| Integer halfspace sums, [archive](../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/archive/e0c0c0d/certified-attention-from-integer-halfspace-sums.tex), [corrected 3.6% edition](../drafts/certified-attention-from-integer-halfspace-sums.tex) and [direct rounding revision](../drafts/certified-attention-from-integer-halfspace-sums-v2.tex) | [Main theorems](KVReads/Halfspace/Theorem.lean) and [axiom audit](KVReads/VerifyHalfspaceAxioms.lean) cover the current 1.439% guarantee, construction and bit costs. A [separate audit](KVReads/VerifyHalfspaceTransfers.lean) checks transfers against visits and storage. [Geometry](KVReads/Halfspace/Geometry/Replay.lean), [sampling](KVReads/Halfspace/Sampling/Replay.lean) and [writer-to-word](KVReads/Halfspace/Replay.lean) replays exercise the implementation. |
| [Fixed grid](../drafts/fixed-grid-contraction-quantization.tex), earlier [scalar](../drafts/fixed-grid-scalar-contractions.tex) and [matrix](../drafts/coupled-fixed-grid-matrix-quantization.tex) papers | [Joined audit](CheckFixedGridQuantizationAxioms.lean) and [edition history](../drafts/scalar-matrix-fixed-grid-contraction-quantization.note.md) |
| [Gradient selection](../drafts/certifying-gradient-selection.tex), earlier [cosine](../drafts/certifying-cosine-topk-without-candidate-grams.tex) and [head-to-full](../drafts/head-to-full-gradient-topk.tex) papers | [Joined audit](CheckGradientSelectionAxioms.lean) and [edition history](../drafts/head-to-full-cosine-certifying-gradient-selection.note.md) |
| [Gauge floors](../drafts/gauge-floors.tex) | [Gauge audit](CheckGaugeFloorsAxioms.lean). The last three families share [an exact replay](ReplayTC.lean). |
| [ReKV compact attention](../drafts/rekv-certified-compact-attention.tex) | Engineering study with no dedicated Lean target. The two RefineKV checks above address separate claims. |

## From Lean files to written work

The entries in the table reach **595** of the 611 project files by following local imports, including helpers, executable tests and audits. Four of the 595 belong only to the [alternative argument](KVReads/Research/README.md). [KVReads](KVReads.lean) is the package import list. The [switching verifier](KVReads/VerifySwitching.lean) adds the remaining **15** files. Its [written result](../artifacts/rekv-followup/theory/result.md) answers a question raised in the mixed-state paper. The full switching result has no dedicated TeX manuscript.

The **13** files outside the Lake project are research and audit material. The [joint audit](../artifacts/joint-attention-reuse-audit-2026-12-01/README.md) describes their relation to the papers.

- The [fixed-histogram result](../records/d3d32a54-89d9-4bd9-a5bc-2b4178354c1c.md) uses [score features](../artifacts/qualia-sprint-2026-12/k1b3/KFeatureBridge.lean), [metadata](../artifacts/qualia-sprint-2026-12/k1b3/KFixedMetadata.lean), [histogram](../artifacts/qualia-sprint-2026-12/k1b3/FixedHistogram.lean) and [minimax](../artifacts/qualia-sprint-2026-12/k1b3/AttentionMinimax.lean) work.
- The [opening-floor record](../records/29d4440e-d41c-4d66-826b-a7fd33ae8d33.md) locates the [RefineKV bridge](../artifacts/qualia-sprint-2026-12/rekv/RefineKVBridge.lean) and [outward count floor](../artifacts/qualia-sprint-2026-12/rekv/OutwardCountFloor.lean).
- The audit keeps identical copies of [score features](../artifacts/joint-attention-reuse-audit-2026-12-01/KFeatureBridge.lean), [metadata](../artifacts/joint-attention-reuse-audit-2026-12-01/KFixedMetadata.lean) and the [RefineKV bridge](../artifacts/joint-attention-reuse-audit-2026-12-01/RefineKVBridge.lean), plus [paper dependencies](../artifacts/joint-attention-reuse-audit-2026-12-01/verification/PaperDependencies.lean), [research dependencies](../artifacts/joint-attention-reuse-audit-2026-12-01/verification/ResearchDependencies.lean), [proof routes](../artifacts/joint-attention-reuse-audit-2026-12-01/verification/ProofRoutes.lean) and [signatures](../artifacts/joint-attention-reuse-audit-2026-12-01/verification/ProofSignatures.lean).

## Reproduce the inventory

From the repository root, run the [static check](../scripts/check_manuscript_coverage.py) with Python 3.12 and Git.

```sh
python3 -B scripts/check_manuscript_coverage.py
```

It compares the links here with Git's file list and follows single-line imports. Linking the package umbrella accounts for the umbrella itself. The implementations must also be reachable from the written entries. The check reports unlisted TeX, broken file links and unreachable Lean sources. It also compares the [integer manifest](HALFSPACE-SHA256SUMS) with the imports of the verifier and the three executable tests and checks all 159 digests. The two later files for the transfer checks are reachable from the separate audit above and sit outside that frozen manifest. This inventory cannot establish theorem correspondence or replace kernel verification.

The [charged manifest](CHARGED-BF16-SHA256SUMS) pins the original 110 files, including the old index. Its raw paths apply at [43ba6a4](https://github.com/robbiemu/sufficient-work/tree/43ba6a4221b72b403f44703509f686729da84f02). On this branch the live index has changed. The check uses the [preserved index](README-43ba6a4.md) for that one digest and checks the other 109 files in place, including every proof source. The manifest and historical proof guide retain their original hashes.
