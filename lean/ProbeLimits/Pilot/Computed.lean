module

public import ProbeLimits.Pilot.Packed.Layer
meta import ProbeLimits.Pilot.Packed.Layer
import Mathlib.Tactic.Eval

/-! Exact evaluation of B(64,505,32,61). The intermediate layers are
proposals. Their equalities are verified in sequence by kernel reduction.
Only the proof uses these literals. Keep their large tables out of compiled
code. The executable replay computes the entry directly with `run`. -/

namespace ProbeLimits.Pilot.Packed

set_option Elab.async false
set_option maxHeartbeats 5000000
set_option maxRecDepth 16384

private noncomputable def at16 : List ℕ := eval% run 0 (layer 0) 16

private theorem checked16 : layer 16 = at16 :=
  checked_layer 16 (rfl : layer 0 = layer 0) (by decide +kernel)

private noncomputable def at28 : List ℕ := eval% run 0 (layer 0) 28

private theorem checked28 : layer 28 = at28 :=
  checked_layer 12 checked16 (by decide +kernel)

private noncomputable def at40 : List ℕ := eval% run 0 (layer 0) 40

private theorem checked40 : layer 40 = at40 :=
  checked_layer 12 checked28 (by decide +kernel)

private noncomputable def at52 : List ℕ := eval% run 0 (layer 0) 52

private theorem checked52 : layer 52 = at52 :=
  checked_layer 12 checked40 (by decide +kernel)

public theorem hinge_value : B 64 505 32 61 = 1185067062696872321 := by
  have spec := row_spec 64 (by decide) 32 (61*570+505)
  rw [ite_eq_left (by decide)] at spec
  change cell (row 64 32) (61*570+505) = B 64 505 32 61 at spec
  rw [← spec, ← lookup_layer _ _ (by decide), show layer 64 = run 52 at52 12 from by
    rw [← checked52,run_layer]]
  decide +kernel

end ProbeLimits.Pilot.Packed
