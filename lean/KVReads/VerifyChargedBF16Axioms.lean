import KVReads.VerifyChargedBF16
import KVReads.AxiomAudit

/-! Enforce the axiom allowlist on the fixed-BF16 proof and its project dependencies. -/

run_cmd do
  -- Some fixture modules contain only examples, so check their imports directly.
  let loaded := (← Lean.getEnv).allImportedModuleNames
  for required in #[`KVReads.SharedMarks.ChargedFixedBF16, `KVReads.SharedMarks.ChargedPacketFixtures,
      `KVReads.SharedMarks.ChargedFP32Fixtures, `KVReads.SharedMarks.ChargedExpFixtures] do
    unless loaded.contains required do
      throwError "Missing fixed-BF16 proof or fixture module {required}"
  KVReads.auditAxioms #[`KVReads.SharedMarks, `KVReads.Moments]
