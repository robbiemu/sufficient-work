module

import KVReads.RefineKV.Feedback
import KVReads.Replay.Feedback
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RefineKV.Feedback, `KVReads.Replay.Feedback]

#print axioms KVReads.RefineKV.Feedback.Enclosure.exp_bounds
#print axioms KVReads.RefineKV.Feedback.enclosures
#print axioms KVReads.RefineKV.Feedback.ratios
#print axioms KVReads.RefineKV.Feedback.inputs_bf16
#print axioms KVReads.RefineKV.Feedback.observations_eq
#print axioms KVReads.RefineKV.Feedback.common_page_reveals
#print axioms KVReads.RefineKV.Feedback.boxDeviation_isGreatest
#print axioms KVReads.RefineKV.Feedback.actualTable_eq
#print axioms KVReads.RefineKV.Feedback.passes_iff
#print axioms KVReads.RefineKV.Feedback.concrete_passes_iff
#print axioms KVReads.RefineKV.Feedback.concrete_sound
#print axioms KVReads.RefineKV.Feedback.before_refresh_is_maximizer
#print axioms KVReads.RefineKV.Feedback.after_refresh_is_maximizer
#print axioms KVReads.RefineKV.Feedback.adaptive_prefix_before_refresh
#print axioms KVReads.RefineKV.Feedback.adaptive_first_grid_stop
#print axioms KVReads.RefineKV.Feedback.fixed_ranked_stop_lower
#print axioms KVReads.RefineKV.Feedback.optimal_common_stops
#print axioms KVReads.RefineKV.Feedback.optimal_common_grid_stops
#print axioms KVReads.RefineKV.Feedback.matched_margin_attained
#print axioms KVReads.RefineKV.Feedback.raw_margin_attained
#print axioms KVReads.RefineKV.Feedback.feedback_separation
#print axioms KVReads.RefineKV.Feedback.randomized_lower
#print axioms KVReads.RefineKV.Feedback.randomized_grid_lower
#print axioms KVReads.RefineKV.Feedback.Selection.planar_selection_bound
#print axioms KVReads.RefineKV.Feedback.Stability.sharedRisk_bounds
#print axioms KVReads.RefineKV.Feedback.Stability.strict_order_preserved
