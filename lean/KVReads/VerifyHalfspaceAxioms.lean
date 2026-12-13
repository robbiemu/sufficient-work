import KVReads.VerifyHalfspace
import KVReads.AxiomAudit

/-! Include the shared coefficient, format and rounding lemmas as well
as every imported declaration in the integer halfspace development. -/

run_cmd do
  let loaded := (← Lean.getEnv).allImportedModuleNames
  for required in #[`KVReads.Halfspace.Geometry, `KVReads.Halfspace.Sampling,
      `KVReads.Halfspace.Tree, `KVReads.Halfspace.Accuracy, `KVReads.Halfspace.Coefficient,
      `KVReads.Halfspace.Reader.Checked, `KVReads.Halfspace.Theorem] do
    unless loaded.contains required do
      throwError "Missing integer halfspace proof module {required}"
  KVReads.auditAxioms #[`KVReads.Halfspace, `KVReads.SharedMarks, `KVReads.Moments]
