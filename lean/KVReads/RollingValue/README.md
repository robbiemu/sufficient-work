# Rolling value refinement in Lean

The proof constructs a group-wide refinement decision over a growing cache and certifies that every head's issued vector satisfies its original weighted-value-RMS bound. The reviewed draft has SHA-256 `80243baa38ee6e123f0f226bc2ddc1fafee552ba93e3b6663bd4d84bd768e3a9` at manuscript revision `0dbe1d327ac43289bd0f973bab689b6d8c1ff684`. [Manuscript](../../../drafts/certified-value-refinement-for-growing-kv-caches.md) · [Pre-Lean review](../../../artifacts/kv-cache-reuse/rolling-proof/review.md)

## Manuscript correspondence

| Claim | Checked declarations | Source |
| --- | --- | --- |
| Lemma 2. Append and seal preserve ordered rows, tile validity, and the protected suffix boundary | `Cache.rows_appendRows`, `Cache.valid_appendRows`, `Cache.sealed_appendRow_prefix`, `Cache.sealed_count` | [Cache](Cache.lean) |
| Lemma 3. Mean intervals, Gram row caps and the Frobenius correction enclose the stored witness | `meanRadius_of_box`, `spectralRadius_of_gramRowCaps` | [Centered](Centered.lean) · [Spectral](Spectral.lean) |
| Lemma 4. One retained witness bounds each mode's numerator error and lower energy | `coarseResidual_le_interval`, `completeResidual_le_rows`, `lowerMassEnergy_le` | [Centered](Centered.lean) |
| Lemma 5. One shared mode per tile, an outward accumulator invariant, and an ideal exact budget | `sharedMode_coarse_iff`, `refinementRead_eq_zero_iff`, `scanNewest_error`, `scanNewest_numerators`, `scanNewest_ideal_budget` | [Rolling](Rolling.lean) |
| Lemma 6. The five retained enclosures certify the actual candidate vector | `emitted_sound`, `residual_iff_weightedRMS` | [Emission](Emission.lean) |
| Lemma 7. Transfer the complete-code bound, including a zero proposal or a change of shift | `completeTransfer_sound`, `zeroComplete_sound`, `smallSupport_zero_sound`, `supportRatio_le_of_endpoints`, `outputBound_shift_iff` | [Complete](Complete.lean) · [Emission](Emission.lean) |
| Theorem 1. Every issued head has a sound bound at the requested tolerance, with explicit group unavailability | `GroupAttempt.ofRolling`, `GroupAttempt.ofComplete`, `GroupAttempt.ofZeroComplete`, `readGroup_sound`, `readGroup_unavailable_iff` | [Reader](Reader.lean) |
| Corollary 8. Signed difference between ordinary query bills | `ordinaryQuery_difference` | [Traffic](Traffic.lean) |

The cache represents published tiles and the exact tail as ordered lists of original rows. The reverse scan builds one chronological mode trace. `scanNewest_numerators` reconstructs the original and selected sums from that trace. `GroupAttempt.ofRolling` uses equality of those sums with the paged numerators to attach the scan's cap to the actual emitted words. `RollingTile.ofRows` gives those semantic sums and caps for the stored row representations. The complete attempt can attach the small-support certificate to a zero vector for one head and use a quotient certificate for another.

The Lean model uses real arithmetic and explicit hypotheses on the directed bounds supplied by the reader. Numerical enclosure construction on the machine, physical encoding and publication, and the measured byte and timing results have separate replay evidence. The traffic theorem uses supplied aligned extents in signed byte arithmetic. [Native numerical and byte audit](../../../artifacts/kv-cache-reuse/rolling-generalization/audit/README.md) · [Two matched pilots](../../../artifacts/kv-cache-reuse/rolling-pilots/README.md)

## Reproduce the check

From `lean/`, using the pinned Lean and Mathlib 4.36.0 project:

~~~sh
rtk proxy lake --wfail build KVReads KVReads.RollingValue.Fixtures KVReads.AxiomAudit
rtk proxy lake env lean -DwarningAsError=true KVReads/VerifyRollingValue.lean
~~~

The audit checks all loaded declarations in the rolling-value modules, with `propext`, `Classical.choice` and `Quot.sound` as the allowed dependencies. It also prints the dependencies of the named theorems and fixtures. The exact fixtures cover three seals, the scalar output and error, a suffix-assisted coarse decision, a second head's veto, equality at the gate, and an empty refinement. The Python review fixture separately exercises a mixed decision to retry and two different complete output modes in one group. [Axiom check](../VerifyRollingValue.lean) · [Exact fixtures](Fixtures.lean) · [Recovery replay](../../../artifacts/kv-cache-reuse/rolling-proof/review.md#reproduce-the-review-fixtures)
