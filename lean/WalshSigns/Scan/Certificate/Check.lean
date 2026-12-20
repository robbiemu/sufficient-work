module

public import WalshSigns.Scan.Certificate.Request
import Mathlib.Tactic.Linarith

/-! The checker sees the mask and the returned array. It verifies the signs
as well as the bounds, so its soundness does not require that the mask came
from the walk.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Certificate

open CappedEnergy (Cap IsSign)
open Outer (Bank Row Table)
open Parameters (lam)

variable {m d : ℕ} {A : Table d} {x : Bank m d} {s : Fin d → ℝ}
  {p : Cap} {z : Row m d → ℝ}

/-- Only one of the two identical labels is needed for each input vector.
The non-strict test accepts equality at the target. -/
def check (s : Fin d → ℝ) (z : Row m d → ℝ) : Bool :=
  decide ((∀ j, s j = 1 ∨ s j = -1) ∧
    ∀ i k, |z ((i, true), k)| + error m d ≤ lam m d)

theorem check_iff (s : Fin d → ℝ) (z : Row m d → ℝ) :
    check s z = true ↔
      (∀ j, IsSign (s j)) ∧ ∀ i k, |z ((i, true), k)| + error m d ≤ lam m d :=
  decide_eq_true_iff

private theorem interval (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hs : ∀ j, IsSign (s j))
    (hz : z = answer p A (unitBank x) s) (i : Fin m) (k : Fin d) :
    abs (|∑ j, A k j * unitBank x i j * s j| - |z ((i, true), k)|) ≤ error m d := by
  rw [hz]
  exact (abs_abs_sub_abs_le _ _).trans
    (answer_error hm hd p hA (unitBank_energy x) hs ((i, true), k))

/-- Completeness at the margin guaranteed by the deterministic walk. -/
theorem check_of_margin (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hz : z = answer p A (unitBank x) s)
    (h : Margin A (unitBank x) s) : check s z = true := by
  refine (check_iff _ _).mpr ⟨h.1, fun i k => ?_⟩
  have hi := (abs_le.mp (interval hm hd hA h.1 hz i k)).1
  linarith only [hi, h.2 i k, twice_error hm hd]

/-- A passing check certifies the original rows, including zero vectors. -/
theorem meets_of_check (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hz : z = answer p A (unitBank x) s)
    (h : check s z = true) : Meets A x s := by
  obtain ⟨hs, hbound⟩ := (check_iff _ _).mp h
  refine restore_bound hs fun i k => ?_
  have hi := (abs_le.mp (interval hm hd hA hs hz i k)).2
  linarith only [hi, hbound i k]

end WalshSigns.Scan.Certificate
