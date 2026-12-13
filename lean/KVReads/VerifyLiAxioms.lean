import KVReads.VerifyLi
import KVReads.AxiomAudit

/-! Audit the proof and all loaded project dependencies. The executable
replays are external tests and cannot be used as premises. -/

run_cmd do
  let loaded := (← Lean.getEnv).allImportedModuleNames
  for required in #[`KVReads.Li, `KVReads.Li.Reader.Writer, `KVReads.Li.Index.Block,
      `KVReads.Li.Grid.Boxes, `KVReads.Li.Marks.Measurable, `KVReads.Li.Reader.Access,
      `KVReads.Li.Cost.Oracle, `KVReads.Li.Reader.Certificate, `KVReads.Li.Accuracy.Integer,
      `KVReads.Li.Reader.Paid, `KVReads.Li.Reader.Blocks, `KVReads.Li.Cost.Asymptotic] do
    unless loaded.contains required do
      throwError "Missing Li proof module {required}"
  KVReads.auditAxioms #[`KVReads.Li, `KVReads.Halfspace, `KVReads.SharedMarks, `KVReads.Moments]
