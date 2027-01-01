module

import WalshSigns.Research.Circulant
import WalshSigns.Research.CirculantLayer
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
    unless definingModule == `WalshSigns.Research.Circulant ||
        definingModule == `WalshSigns.Research.CirculantLayer ||
        definingModule == `WalshSigns.Research.CirculantFourier do continue
    checked := checked + 1
    let unexpected := (← collectAxioms name).filter fun axiomName => !allowed.contains axiomName
    unless unexpected.isEmpty do
      logError m!"{name} depends on unexpected axioms {unexpected.toList}"
  if checked = 0 then
    throwError "No circulant declarations were loaded for the axiom audit"
  logInfo m!"Audited {checked} declarations for dependencies outside {allowed.toList}"

#print axioms WalshSigns.Circulant.standard
#print axioms WalshSigns.Circulant.gram
#print axioms WalshSigns.Circulant.kernel_spectrum
#print axioms WalshSigns.Circulant.endpoints_gram
#print axioms WalshSigns.Circulant.lift_gram
#print axioms WalshSigns.Circulant.lift_bound
#print axioms WalshSigns.Circulant.endpoint_certificate
#print axioms WalshSigns.Circulant.hadamard_edge_zero
