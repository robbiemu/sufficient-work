module

import WalshSigns.Research.PaleySplit
meta import Lean.Elab.Command
meta import Lean.Util.CollectAxioms

open Lean Elab Command

/- Check the transitive dependencies of the public proof and its helpers. -/
run_cmd do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  let mut checked : Nat := 0
  for (name, _) in env.constants do
    let some idx := env.getModuleIdxFor? name | continue
    unless env.allImportedModuleNames[idx]? == some `WalshSigns.Research.PaleySplit do continue
    let unexpected := (← collectAxioms name).filter fun n => !allowed.contains n
    unless unexpected.isEmpty do
      throwError m!"{name} depends on unexpected axioms {unexpected.toList}"
    checked := checked + 1
  if checked == 0 then
    throwError "The Paley split audit loaded no project declarations"
  logInfo m!"Audited {checked} declarations against {allowed.toList}"

#print axioms WalshSigns.PaleySplit.distance_bound
#print axioms WalshSigns.PaleySplit.gram_energy
#print axioms WalshSigns.PaleySplit.greedy_split
