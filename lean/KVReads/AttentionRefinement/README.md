# Certifying attention while refining keys and values in Lean

The proof target is `KVReads.AttentionRefinement`. The manuscript revision is `7065c5f115edfa8df29a6523495bf7eb07d42fb9` and the TeX SHA-256 is `4acbaddc52f124d1059a856d7fe2f1d5e512b4b643ffd55e34100cb04de3edf6`. [Pinned manuscript](https://github.com/robbiemu/sufficient-work/blob/7065c5f115edfa8df29a6523495bf7eb07d42fb9/drafts/certifying-attention-refinement.tex)

## Manuscript correspondence

| Manuscript step | Checked declarations | Source |
| --- | --- | --- |
| Centered page residual, then the interval and rowwise caps | `weightedResidual_decomposition`, `pageResidual_le_projected`, `pageResidual_le_interval`, `pageResidual_le_min` | [Page residual](PageResidual.lean) |
| Normalize the error of the actual proposed vector and check every sharing head | `output_decomposition`, `DenominatorLower.ofWeightIntervals`, `guard_sound`, `groupGuard_sound`, `denseOutput_zero_of_scale_zero` | [Output](Output.lean) · [Guard](Guard.lean) |
| Replace a page's stored contribution | `replacePage_eq_recompute`, `replacePage_bound` | [Replacement](Replacement.lean) |
| Determine and attain the best relative approximation error | `Moments.bestError_polynomial_minimax`, `Moments.bestError_width`, `Moments.best_polynomial_estimator` | [Approximation identity](../Moments/Interval.lean) · [Estimator](../Moments/Decision.lean) |
| Prove alternation by improving any residual with too few alternating extrema | `Moments.bestError_alternates_on_interval` | [Alternation](../Moments/Alternation.lean) · [Sign separator](../Moments/Alternation/Separator.lean) · [Small perturbation](../Moments/Alternation/Perturbation.lean) |
| Use the explicit nodal weights, cancel the moments, and obtain the exponential sum identity | `Moments.signedNodalWeight_eq`, `Moments.signedNodalWeight_spec` | [Lagrange witness](../Moments/Alternation/NodalWeights.lean) |
| Replicate rows and prove the deterministic and expected lower bounds | `Moments.indistinguishable_pair_of_weights`, `Moments.indistinguishable_pair`, `Moments.sharpMinimax_isLeast`, `Moments.expected_lower_bound` | [Replication](../Moments/Replication.lean) · [Alternating witness](../Moments/Alternation/Witness.lean) · [Minimax](../Moments/Minimax.lean) |
| Exceed a strict tolerance on one of the two histories | `Moments.lt_normalizedLoss_or_opposite`, `Moments.lt_expectedLoss_or_opposite` | [Deterministic loss](../Moments/Decision.lean) · [Expected loss](../Moments/Expected.lean) |
| Evaluate the zero-width case from the zeroth moment and the row count | `Moments.bestError_singleton`, `Moments.History.output_eq_zeroth_of_singleton` | [Zero-width error](../Moments/Interval.lean) · [Zeroth moment](../Moments/History.lean) |
| Explicit 128-row ambiguity from representable BF16 operands | `Moments.Parity.bf16_witness128`, `Moments.Parity.bf16_operand_multisets`, `Moments.Parity.bf16_degree_one_bounds` | [Witness](../Moments/Parity.lean) · [BF16 operands](../Moments/Parity/Operands.lean) |
| Exact expansion and count floor for mixed-state RefineKV | `RefineKV.updatedBound_sound`, `RefineKV.PageTable.bound_antitone`, `RefineKV.PageTable.countFloor_le_bound_of_card_le`, `RefineKV.Example.surviving_page_risk_increases` | [Shared RefineKV proofs](../RefineKV/README.md) |
| Appendix A Gram bound and matrix witness | `keyNumerator_le_largestEigenvalue`, `largestEigenvalue_le_gramDefect`, `checkSpectralWitness_sound`, `HeadCertificate.withCheckedSpectralKey_keyCap` | [Gram](SpectralGram.lean) · [Enclosure](SpectralEnclosure.lean) · [Checker](SpectralWitness.lean) · [Guard integration](Spectral.lean) |
| Spectral subset with a triangle bound on the remaining rows | `keyNumerator_le_subset_spectral`, `HeadCertificate.withSubsetSpectralKey` | [Subset bound](SpectralSubset.lean) · [Guard integration](Spectral.lean) |
| Exact dense-loop counts for forming the Gram and checking the witness | `DenseSpectral.gram_value`, `DenseSpectral.gram_arithmetic`, `DenseSpectral.witness_value`, `DenseSpectral.witness_arithmetic` | [Arithmetic counts](SpectralCost.lean) |

The guard uses finite pages with nonempty rows, valid nonnegative weight intervals and residual caps, and a positive lower endpoint for the product of mass and the maximum original value norm. A page replacement updates the sum of stored bounds. If the candidate output changes, the bounds for any affected terms must hold for the new candidate.

For mixed moments, the observation contains the score multiset, the actual maximum value norm, and moments of all degrees through `r`. The separator gives a polynomial perturbation with the right sign at all extrema unless there are `r + 2` alternating extrema. The exact Lagrange weights cancel those moments. The lower bound rounds each replication count up and uses the ceiling bound to choose a finite replication scale for any strict tolerance. The 128-row constructions certify their own explicit radius.

The matrix witness checker verifies exact rational inputs. Its proof uses the entry errors, defect row sums and positive semidefiniteness of the supplied factor product. The packed-layout and decoder measurements come from the experimental records. [Packed-layout replay](../../../records/7697b28c-157f-4341-beeb-c184a265bbe7.md) · [Spectral replay](../../../records/83db1086-d250-4897-bf5d-25e9c2535a9b.md)

For `n` rows of value width `d`, the dense rational loop forms the Gram in `3nd²` scalar operations and checks the witness in `2d³ + 6d²` scalar operations once the Gram is supplied. These counts charge addition, subtraction, multiplication and absolute value. Selection, factor construction, comparisons and operand widths have separate costs.

## Reproduce the checks

From `lean/`, use the pinned toolchain and dependency manifest. The project [setup and toolchain](../../README.md#reproduce-the-checks) describes the Mathlib cache.

```bash
set -o pipefail
lake --wfail build KVReads.AttentionRefinement KVReads.AxiomAudit KVReads.Replay.AttentionRefinement
lake env lean -DwarningAsError=true KVReads/VerifyAttentionRefinement.lean
lake env lean --run KVReads/Replay/AttentionRefinement.lean \
  | python3 KVReads/Replay/reference.py attention --check
```

The exact replay checks all seven parity degrees, a replaced page cap, and a four-row witness where the centered bound wins. Its spectral cases check candidate-dependent bounds, a strictly tighter verified key cap, and fallback on a failed witness. The audit checks transitive axiom dependencies for the proof and replay modules. [Exact replay](../Replay/AttentionRefinement.lean) · [Axiom audit](../VerifyAttentionRefinement.lean)
