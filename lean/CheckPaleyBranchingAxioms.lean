module

import WalshSigns.Research.PaleyExtension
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
    let mod := env.allImportedModuleNames[idx]?
    unless mod == some `WalshSigns.Research.PaleyBranching ||
        mod == some `WalshSigns.Research.PaleyExtension do continue
    let unexpected := (← collectAxioms name).filter fun n => !allowed.contains n
    unless unexpected.isEmpty do
      throwError m!"{name} depends on unexpected axioms {unexpected.toList}"
    checked := checked + 1
  if checked == 0 then
    throwError "The Paley branching audit loaded no project declarations"
  logInfo m!"Audited {checked} declarations against {allowed.toList}"

#print axioms WalshSigns.PaleyBranching.swap_histogram
#print axioms WalshSigns.PaleyBranching.unique_extension
#print axioms WalshSigns.PaleyBranching.five_anchors
#print axioms WalshSigns.PaleyBranching.trials_le
#print axioms WalshSigns.PaleyBranching.greedy_bound
#print axioms WalshSigns.PaleyBranching.moment_le
#print axioms WalshSigns.PaleyBranching.trials_by_separation
#print axioms WalshSigns.PaleyBranching.selection_count
#print axioms WalshSigns.PaleyBranching.forget_order
#print axioms WalshSigns.PaleyBranching.supply_from_choices
