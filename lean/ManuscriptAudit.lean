module

public meta import Lean.Elab.Command
public meta import Lean.Util.CollectAxioms

/-! Audit the transitive axiom dependencies of each manuscript and all of its source modules. -/

public meta section

open Lean Elab Command

namespace ManuscriptAudit

private def sourceModule (path : System.FilePath) : Name :=
  (path.withExtension "").components.foldl Name.str Name.anonymous

/-- Run from the Lake project root. Refuse to certify a namespace containing an unloaded Lean file. -/
def check (root : Name) : CommandElabM Unit := do
  let env ← getEnv
  let rootPath : System.FilePath := root.toString
  let paths ← liftIO rootPath.walkDir
  let expected := (paths.filter (fun path ↦ path.extension == some "lean")).push
    (rootPath.withExtension "lean")
  for path in expected do
    let m := sourceModule path
    unless env.allImportedModuleNames.contains m do
      logError m!"{m} is a manuscript source module and is missing from the audit imports"
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  let mut checked : Nat := 0
  for (decl, _) in env.constants do
    let some index := env.getModuleIdxFor? decl | continue
    let some m := env.allImportedModuleNames[index]? | continue
    unless root.isPrefixOf m do continue
    checked := checked + 1
    let unexpected := (← collectAxioms decl).filter fun axiomName ↦ !allowed.contains axiomName
    unless unexpected.isEmpty do
      logError m!"{decl} depends on unexpected axioms {unexpected.toList}"
  if checked = 0 then
    throwError "No declarations from {root} were loaded for the axiom audit"
  logInfo m!"Audited {checked} declarations across {expected.size} {root} source modules"

end ManuscriptAudit
