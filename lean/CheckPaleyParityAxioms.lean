module

import WalshSigns.PaleyWords
meta import Lean.Elab.Command
meta import Lean.Util.CollectAxioms

open Lean Elab Command

/- Audit both modules separately so an empty import cannot pass silently. -/
run_cmd do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  for target in #[`WalshSigns.PaleyParity, `WalshSigns.PaleyWords] do
    let mut checked : Nat := 0
    for (name, _) in env.constants do
      let some idx := env.getModuleIdxFor? name | continue
      unless env.allImportedModuleNames[idx]? == some target do continue
      let unexpected := (← collectAxioms name).filter fun n => !allowed.contains n
      unless unexpected.isEmpty do
        throwError m!"{name} depends on unexpected axioms {unexpected.toList}"
      checked := checked + 1
    if checked == 0 then
      throwError m!"The Paley parity audit loaded no declarations of {target}"
    logInfo m!"Audited {checked} declarations from {target} against {allowed.toList}"

#print axioms WalshSigns.PaleyParity.Signs.sign_table
#print axioms WalshSigns.PaleyParity.Panel.delta_points
#print axioms WalshSigns.PaleyParity.Panel.four_row_parity
#print axioms WalshSigns.PaleyParity.Panel.cells_even
#print axioms WalshSigns.PaleyParity.Panel.balanced
#print axioms WalshSigns.PaleyParity.Monodromy.normal_form
#print axioms WalshSigns.PaleyParity.Monodromy.sum_L
#print axioms WalshSigns.PaleyParity.Monodromy.determinant_sum
#print axioms WalshSigns.PaleyParity.Panel.parameter_signs
#print axioms WalshSigns.PaleyParity.Panel.five_curve_of_word
#print axioms WalshSigns.PaleyParity.Panel.four_row_parity_of_word
#print axioms WalshSigns.PaleyParity.Panel.cells_even_of_word
#print axioms WalshSigns.PaleyParity.Panel.balanced_of_word
