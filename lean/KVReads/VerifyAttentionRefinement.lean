module

import KVReads.AttentionRefinement
import KVReads.Replay.AttentionRefinement
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.AttentionRefinement, `KVReads.Moments,
  `KVReads.RefineKV, `KVReads.Replay.AttentionRefinement]

#print axioms KVReads.AttentionRefinement.weightedResidual_decomposition
#print axioms KVReads.AttentionRefinement.pageResidual_le_projected
#print axioms KVReads.AttentionRefinement.pageResidual_le_interval
#print axioms KVReads.AttentionRefinement.pageResidual_le_min
#print axioms KVReads.AttentionRefinement.output_decomposition
#print axioms KVReads.AttentionRefinement.DenominatorLower.ofWeightIntervals
#print axioms KVReads.AttentionRefinement.guard_sound
#print axioms KVReads.AttentionRefinement.groupGuard_sound
#print axioms KVReads.AttentionRefinement.denseOutput_zero_of_scale_zero
#print axioms KVReads.AttentionRefinement.replacePage_eq_recompute
#print axioms KVReads.AttentionRefinement.replacePage_bound
#print axioms KVReads.Moments.bestError_polynomial_minimax
#print axioms KVReads.Moments.bestError_width
#print axioms KVReads.Moments.bestError_pos
#print axioms KVReads.Moments.bestError_singleton
#print axioms KVReads.Moments.History.output_eq_zeroth_of_singleton
#print axioms KVReads.Moments.bestError_alternates
#print axioms KVReads.Moments.bestError_alternates_on_interval
#print axioms KVReads.Moments.exists_separator_of_no_alternation
#print axioms KVReads.Moments.exists_smaller_residual
#print axioms KVReads.Moments.signedNodalWeight_eq
#print axioms KVReads.Moments.signedNodalWeight_spec
#print axioms KVReads.Moments.indistinguishable_pair_of_weights
#print axioms KVReads.Moments.best_polynomial_estimator
#print axioms KVReads.Moments.indistinguishable_pair
#print axioms KVReads.Moments.History.opposite_moment
#print axioms KVReads.Moments.lt_normalizedLoss_or_opposite
#print axioms KVReads.Moments.lt_expectedLoss_or_opposite
#print axioms KVReads.Moments.sharpMinimax_isLeast
#print axioms KVReads.Moments.expected_lower_bound
#print axioms KVReads.Moments.Parity.card_row
#print axioms KVReads.Moments.Parity.history_observe
#print axioms KVReads.Moments.Parity.history_value_multiset
#print axioms KVReads.Moments.Parity.history_half_separation
#print axioms KVReads.Moments.Parity.bf16_score
#print axioms KVReads.Moments.Parity.bf16_value
#print axioms KVReads.Moments.Parity.bf16_witness128
#print axioms KVReads.Moments.Parity.bf16_operand_multisets
#print axioms KVReads.Moments.Parity.bf16_degree_one_bounds
#print axioms KVReads.AttentionRefinement.keyNumerator_le_largestEigenvalue
#print axioms KVReads.AttentionRefinement.largestEigenvalue_le_gramDefect
#print axioms KVReads.AttentionRefinement.checkSpectralWitness_sound
#print axioms KVReads.AttentionRefinement.checked_weightedGram_rayleighUpper
#print axioms KVReads.AttentionRefinement.guard_sound_of_gramDefect
#print axioms KVReads.AttentionRefinement.HeadCertificate.withCheckedSpectralKey_keyCap
#print axioms KVReads.AttentionRefinement.keyNumerator_le_subset_spectral
#print axioms KVReads.AttentionRefinement.DenseSpectral.gram_value
#print axioms KVReads.AttentionRefinement.DenseSpectral.gram_arithmetic
#print axioms KVReads.AttentionRefinement.DenseSpectral.witness_value
#print axioms KVReads.AttentionRefinement.DenseSpectral.witness_arithmetic
#print axioms KVReads.AttentionRefinement.DenseSpectral.witness_arithmetic_le
#print axioms KVReads.RefineKV.updatedBound_sound
#print axioms KVReads.RefineKV.PageTable.countFloor_le_bound_of_card_le
#print axioms KVReads.RefineKV.Example.surviving_page_risk_increases
#print axioms KVReads.Replay.AttentionRefinement.spectralBoundary
#print axioms KVReads.Replay.AttentionRefinement.spectralFixture_rayleighUpper
#print axioms KVReads.Replay.AttentionRefinement.Joint.guardFixture_certified
#print axioms KVReads.Replay.AttentionRefinement.CenteredPage.selected_page_cap
#print axioms KVReads.Replay.AttentionRefinement.CenteredPage.guard_certified
#print axioms KVReads.Replay.AttentionRefinement.SelectedKey.improvement_and_fallback
