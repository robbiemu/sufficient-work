module

public meta import Lean.Elab.Command
public meta import Lean.Util.CollectAxioms

public meta section

open Lean Elab Command

namespace KVReads

/-- Audit every loaded declaration defined under the given module prefixes.
Every prefix must be present so a missing import fails the verification. -/
def auditAxioms (prefixes : Array Name) : CommandElabM Unit := do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for modulePrefix in prefixes do
    let mut checked : Nat := 0
    for (name, _) in env.constants do
      let some moduleIdx := env.getModuleIdxFor? name | continue
      let some definingModule := env.allImportedModuleNames[moduleIdx]? | continue
      unless modulePrefix.isPrefixOf definingModule do continue
      checked := checked + 1
      let unexpected := (← collectAxioms name).filter fun axiomName => !allowed.contains axiomName
      unless unexpected.isEmpty do
        logError m!"{name} depends on unexpected axioms {unexpected.toList}"
    if checked = 0 then
      throwError "No declarations were loaded for the axiom audit of {modulePrefix}"
    logInfo m!"Audited {checked} declarations in {modulePrefix} for dependencies outside {allowed.toList}"

end KVReads
