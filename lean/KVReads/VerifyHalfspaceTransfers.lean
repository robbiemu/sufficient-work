import KVReads.Halfspace.TransferBounds
import KVReads.AxiomAudit

/-! Check the accounting lemmas separately from the pinned manuscript proof. -/

#print axioms KVReads.Halfspace.Transfer.head_ge
#print axioms KVReads.Halfspace.Certified.transfer_floor
#print axioms KVReads.Halfspace.Transfer.single_cut_le_storage

run_cmd KVReads.auditAxioms #[`KVReads.Halfspace.TransferBounds]
