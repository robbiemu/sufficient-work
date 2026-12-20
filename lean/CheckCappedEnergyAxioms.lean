module

import WalshSigns.Research.CappedEnergy
meta import Lean.Elab.Command
meta import Lean.Util.CollectAxioms

open Lean Elab Command

/- Check transitive dependencies of declarations from the compiled project modules. -/
run_cmd do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  let mut checked : Nat := 0
  for (name, _) in env.constants do
    let some moduleIdx := env.getModuleIdxFor? name | continue
    let some definingModule := env.allImportedModuleNames[moduleIdx]? | continue
    unless (`WalshSigns.Research).isPrefixOf definingModule do continue
    checked := checked + 1
    let unexpected := (← collectAxioms name).filter fun axiomName => !allowed.contains axiomName
    unless unexpected.isEmpty do
      logError m!"{name} depends on unexpected axioms {unexpected.toList}"
  if checked = 0 then
    throwError "No capped energy declarations were loaded for the axiom audit"
  logInfo m!"Audited {checked} declarations for dependencies outside {allowed.toList}"

#print axioms WalshSigns.CappedEnergy.Cap.pair_mean
#print axioms WalshSigns.CappedEnergy.Cap.half_le
#print axioms WalshSigns.CappedEnergy.Cap.excess_merge
#print axioms WalshSigns.CappedEnergy.Cap.column_bounds
#print axioms WalshSigns.CappedEnergy.orient_spec
#print axioms WalshSigns.CappedEnergy.step_spec
#print axioms WalshSigns.CappedEnergy.select_spec
