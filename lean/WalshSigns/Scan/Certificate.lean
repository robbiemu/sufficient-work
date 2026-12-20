module

public import WalshSigns.Scan.Certificate.Work
public import WalshSigns.Scan.Packing.Division

/-! # Checking the mask within the selection bound

The checker takes a normalized bank and calls the supplied evaluator on one
linear block. With the correct response it accepts every mask satisfying the
walk's margin. Every accepted mask meets the peak bound on the original bank.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Certificate

open CappedEnergy (IsSign energy)
open Outer (Bank Cells Row Table)
open Padding (height)
open Parameters (L)

abbrev Routine (m d : ℕ) :=
  Cells m d → Cells m d → ℕ → Blocks.Request (height d) → Packing.Run (Row m d → ℝ)

variable {m d : ℕ} {A : Table d} {x u : Bank m d} {s : Fin d → ℝ} {r : Routine m d}

def call (r : Routine m d) (u : Bank m d) (s : Fin d → ℝ) : Packing.Run (Row m d → ℝ) :=
  r (U m d) (V u) (R m d) (request s)

/-- The normalization cost is separate. The returned peak tracks the
integer registers of the supplied block routine. -/
def run (r : Routine m d) (u : Bank m d) (s : Fin d → ℝ) : Packing.Run Bool :=
  let z := call r u s
  ⟨check s z.out, localWork u + z.work, z.peak⟩

theorem ready (hm : 0 < m) (hd : 0 < d) (hu : ∀ i, energy (u i) ≤ 1) :
    0 < R m d ∧ R m d ≤ 2 ^ Setup.precision m d ∧
    ∀ l j, |U m d l j| ≤ (R m d : ℤ) ∧ |V u l j| ≤ (R m d : ℤ) :=
  ⟨R_pos hm hd, R_le hm hd, channels hu⟩

theorem run_of_margin (hm : 0 < m) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hz : (call r (unitBank x) s).out = answer (Setup.cap hm hd) A (unitBank x) s)
    (h : Margin A (unitBank x) s) : (run r (unitBank x) s).out = true :=
  check_of_margin hm hd hA hz h

theorem meets_of_run (hm : 0 < m) (hd : 0 < d) (hA : ∀ i j, IsSign (A i j))
    (hz : (call r (unitBank x) s).out = answer (Setup.cap hm hd) A (unitBank x) s)
    (h : (run r (unitBank x) s).out = true) : Meets A x s :=
  meets_of_check hm hd hA hz h

theorem run_within {W B : ℕ} (hm : 0 < m) (hd : 0 < d) (hu : ∀ i, energy (u i) ≤ 1)
    (hc : (call r u s).Within W B) :
    (run r u s).Within (m * d * (4096 * (L m d + 1) ^ 2) + W) B :=
  ⟨Nat.add_le_add (localWork_le hm hd hu) hc.work, hc.peak⟩

end WalshSigns.Scan.Certificate
