module

import KVReads.RefineKV.Switching
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RefineKV.Switching]

#print axioms KVReads.RefineKV.Switching.reachable_iff_prefixUnion
#print axioms KVReads.RefineKV.Switching.common_bounds
#print axioms KVReads.RefineKV.Switching.target_bounds
#print axioms KVReads.RefineKV.Switching.decoy_bounds
#print axioms KVReads.RefineKV.Switching.observations_eq
#print axioms KVReads.RefineKV.Switching.common_page_reveals
#print axioms KVReads.RefineKV.Switching.inputs_bf16
#print axioms KVReads.RefineKV.Switching.actualTable_eq
#print axioms KVReads.RefineKV.Switching.concrete_passes_iff
#print axioms KVReads.RefineKV.Switching.headScore_from_rows
#print axioms KVReads.RefineKV.Switching.refresh_sound
#print axioms KVReads.RefineKV.Switching.initialSwitch_stop_lower
#print axioms KVReads.RefineKV.Switching.initialSwitch_attains
#print axioms KVReads.RefineKV.Switching.initialSwitch_grid_attains
#print axioms KVReads.RefineKV.Switching.adaptive_before_max
#print axioms KVReads.RefineKV.Switching.adaptive_after_max
#print axioms KVReads.RefineKV.Switching.adaptive_first_certified_stop
#print axioms KVReads.RefineKV.Switching.adaptive_first_certified_grid_stop
#print axioms KVReads.RefineKV.Switching.optimal_fixed_stops
#print axioms KVReads.RefineKV.Switching.optimal_fixed_grid_stops
#print axioms KVReads.RefineKV.Switching.certified_switch_attains
#print axioms KVReads.RefineKV.Switching.raw_switch_attained
#print axioms KVReads.RefineKV.Switching.raw_fixed_attained
#print axioms KVReads.RefineKV.Switching.feedback_separation
