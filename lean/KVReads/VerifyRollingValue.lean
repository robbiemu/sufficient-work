module

import KVReads.RollingValue
import KVReads.RollingValue.Fixtures
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RollingValue]

#print axioms KVReads.RollingValue.Cache.rows_appendRows
#print axioms KVReads.RollingValue.Cache.valid_appendRows
#print axioms KVReads.RollingValue.Cache.sealed_count
#print axioms KVReads.RollingValue.meanRadius_of_box
#print axioms KVReads.RollingValue.spectralRadius_of_gramRowCaps
#print axioms KVReads.RollingValue.coarseResidual_le_interval
#print axioms KVReads.RollingValue.completeResidual_le_rows
#print axioms KVReads.RollingValue.sharedMode_coarse_iff
#print axioms KVReads.RollingValue.scanNewest_error
#print axioms KVReads.RollingValue.scanNewest_numerators
#print axioms KVReads.RollingValue.scanNewest_ideal_budget
#print axioms KVReads.RollingValue.emitted_sound
#print axioms KVReads.RollingValue.completeTransfer_sound
#print axioms KVReads.RollingValue.smallSupport_zero_sound
#print axioms KVReads.RollingValue.zeroComplete_sound
#print axioms KVReads.RollingValue.GroupAttempt.ofRolling
#print axioms KVReads.RollingValue.GroupAttempt.ofComplete
#print axioms KVReads.RollingValue.readGroup_sound
#print axioms KVReads.RollingValue.readGroup_unavailable_iff
#print axioms KVReads.RollingValue.ordinaryQuery_difference
#print axioms KVReads.RollingValue.Fixtures.threeSeals
#print axioms KVReads.RollingValue.Fixtures.sharedGate
#print axioms KVReads.RollingValue.Fixtures.scalarOutput
