# Exact shared-mark retrieval

The accompanying paper proves a bounded-score growth result for finite BF16 operands. The Lean package checks the retrieval invariant for one shared tape, including adaptive raises, early stops, and the conditional law of the next band. It uses a separate level map so the stored word can be a real mark or a finite code. [Paper (PDF)](../../../drafts/shared-mark-retrieval-fixed-bf16.pdf) · [TeX source](../../../drafts/shared-mark-retrieval-fixed-bf16.tex)

## Paper correspondence

| Manuscript step | Checked declarations in `KVReads.SharedMarks` | Source |
| --- | --- | --- |
| Maintain the paid view and buy each new address once | `expose_paidView`, `bandView_iff_newly_paid`, `bandView_disjoint_of_le` | [View](View.lean) |
| Reproduce every reached mask and the whole adaptive trace | `adaptive_trace_eq`, `adaptive_head_masks`, `adaptive_trace_realizes` | [Adaptive](Adaptive.lean) |
| Identify the complete transcript's fiber with the paid view | `trace_fiber_iff`, `finiteTrace_fits_iff` | [Adaptive](Adaptive.lean) · [FiniteTrace](FiniteTrace.lean) |
| Condition on that history and the next address pattern | `conditionalTrace_rectangle`, `conditionalTrace_bandProbability`, `conditionalTrace_bandRectangle` | [FiniteTrace](FiniteTrace.lean) |
| Split a real uniform interval and complete the tape after the raise | `intervalLaw_affine`, `intervalLaw_split`, `idealRaiseCompletesTape` | [IntervalLaw](IntervalLaw.lean) |
| Disintegrate the real tape after observing the exact revealed coordinates | `idealRevealDisintegration` | [IntervalKernel](IntervalKernel.lean) |
| Decode ordered geometric gaps with the same joint mass | `Gaps.select_unseen`, `Gaps.fixedWidthEquiv`, `Gaps.mass_encode`, `Gaps.firstHit_mass` | [Gaps](Gaps.lean) |

The controller reads paid views and prior replies. It can stop or raise any regional cutoff monotonically. A dominated head cut yields the same decision with the stored mark as with the complete tape. The finite law counts complete tapes in the actual adaptive fiber. The real law conditions on a possible band pattern and factors the law of the newly paid values and the remaining upper intervals. Iteration over a measurable controller is the paper's analytic composition of these transition laws. Exact BF16 score arithmetic, the Python bit implementation, fallback amortization, and FP32 concentration and rounding are checked by the written arguments and the cited arithmetic replays. [Proof and numerical boundary](../../../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/reference/proof.md) · [Existing Lean directed-read correspondence](../RollingValue/DirectedSnapshotOverview.md)

## Reproduce the checks

Use the pinned Lean 4.36.0 toolchain and Mathlib revision fc4f59e577feb1a4956671bc04ac18aaaf8cd842. Run from `lean/`. Dependency checkouts can use the project's existing Mathlib cache.

~~~sh
rtk proxy lake --wfail build KVReads.SharedMarks KVReads.SharedMarks.AdaptiveFixture KVReads.SharedMarks.GapFixture KVReads.AxiomAudit
rtk proxy lake env lean -DwarningAsError=true KVReads/VerifySharedMarks.lean
rtk proxy lake env lean -DwarningAsError=true --run KVReads/SharedMarks/GapFixture.lean
rtk proxy python3 -B KVReads/SharedMarks/check_joint_law.py
~~~

The warnings-as-errors build and audit pass. The audit checks 349 loaded declarations in the shared-mark modules and fixtures. The named theorem dependencies use only `propext`, `Classical.choice` and `Quot.sound`. [Axiom audit](../VerifySharedMarks.lean)

The adaptive fixture enumerates all 64 tapes for three rows and four right-endpoint words. Three tapes share the reference trace, including its explicit stop, and two of those three hit the next cutoff. The gap fixture raises the cutoff from $1/4$ to $1/2$. Among unseen addresses $[0,2,3,5,7]$, it emits $[2,5]$ with mass $8/243$. It also compares the entire first-gap distribution against all 32 dense Bernoulli assignments and covers empty and full bands. The separate Python enumeration checks 7,731 row-constraint views and 30,629 address patterns. [Adaptive fixture](AdaptiveFixture.lean) · [Gap fixture](GapFixture.lean) · [Dense enumeration](check_joint_law.py)
