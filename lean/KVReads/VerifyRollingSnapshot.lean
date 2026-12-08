module

import KVReads.RollingValue
import KVReads.RollingValue.SnapshotFixture
import KVReads.RollingValue.SnapshotOrderFixture
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RollingValue]

#print axioms KVReads.RollingValue.Cache.flattenRows_appendRows
#print axioms KVReads.RollingValue.Cache.outputBound_iff_visible
#print axioms KVReads.RollingValue.SealedValues.original_sum
#print axioms KVReads.RollingValue.SealedValues.selected_sum
#print axioms KVReads.RollingValue.SealedValues.decisions_eq_ofFn_mode
#print axioms KVReads.RollingValue.RecenteredComplete.attempt
#print axioms KVReads.RollingValue.readSnapshot_sound
#print axioms KVReads.RollingValue.SealedValues.refinementRead_eq
#print axioms KVReads.RollingValue.SealedValues.ordinarySnapshot_difference
#print axioms KVReads.RollingValue.SnapshotFixture.skipped_refinement
#print axioms KVReads.RollingValue.SnapshotFixture.refinement_bill
#print axioms KVReads.RollingValue.SnapshotFixture.mixedVetoRecovery
#print axioms KVReads.RollingValue.SnapshotFixture.recenteredRecovery
#print axioms KVReads.RollingValue.SnapshotFixture.exhausted
#print axioms KVReads.RollingValue.SnapshotOrderFixture.empty_suffix_numerator
#print axioms KVReads.RollingValue.SnapshotOrderFixture.protected_suffix_numerator
