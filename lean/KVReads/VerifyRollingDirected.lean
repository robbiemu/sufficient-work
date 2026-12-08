module

import KVReads.RollingValue.DirectedSnapshotFixture
import KVReads.RollingValue.SnapshotOrderFixture
meta import KVReads.AxiomAudit

run_cmd KVReads.auditAxioms #[`KVReads.RollingValue]

#print axioms KVReads.RollingValue.Cache.flattenRows_appendRows
#print axioms KVReads.RollingValue.Cache.outputBound_iff_visible
#print axioms KVReads.RollingValue.DirectedTileBounds.encloses
#print axioms KVReads.RollingValue.DirectedSnapshot.analytic_scan
#print axioms KVReads.RollingValue.DirectedSnapshot.original_sum
#print axioms KVReads.RollingValue.DirectedSnapshot.selected_sum
#print axioms KVReads.RollingValue.DirectedSnapshot.decisions_eq_ofFn_mode
#print axioms KVReads.RollingValue.DirectedSnapshot.mass_le
#print axioms KVReads.RollingValue.DirectedSnapshot.energy_le
#print axioms KVReads.RollingValue.DirectedSnapshot.le_upperMass
#print axioms KVReads.RollingValue.DirectedMixedOutput.carried_pos
#print axioms KVReads.RollingValue.DirectedMixedOutput.isEmpty_of_nonpos
#print axioms KVReads.RollingValue.readDirectedSnapshot_first_success_iff
#print axioms KVReads.RollingValue.readDirectedSnapshot_unavailable_iff
#print axioms KVReads.RollingValue.readDirectedSnapshot_visible
#print axioms KVReads.RollingValue.DirectedSnapshot.refinementRead_eq
#print axioms KVReads.RollingValue.DirectedSnapshot.ordinaryDirected_difference
#print axioms KVReads.RollingValue.DirectedSnapshotFixture.refinement_reads
#print axioms KVReads.RollingValue.DirectedSnapshotFixture.ordinary_bytes_gap
#print axioms KVReads.RollingValue.DirectedSnapshotFixture.zero_energy_declines_mixed
#print axioms KVReads.RollingValue.DirectedSnapshotFixture.exact_reader_order
#print axioms KVReads.RollingValue.DirectedSnapshotFixture.zero_energy_recovery
