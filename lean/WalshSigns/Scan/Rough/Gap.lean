module

public import WalshSigns.Scan.Grid
public import WalshSigns.Scan.Rough.Conditional
public import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The squared gap of a coordinate after the next move. The time-dependent
weight is updated by one division per round. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (IsSign)

variable {q : ℕ}

def decay (q : ℕ) : ℝ := 1 - (1 / (q : ℝ)) ^ 2

theorem decay_pos (hq : 1 < q) : 0 < decay q := by
  have hqr : (1 : ℝ) < q := by exact_mod_cast hq
  have h : 1 / (q : ℝ) < 1 := (div_lt_one (by positivity)).mpr hqr
  unfold decay
  nlinarith [show 0 ≤ 1 / (q : ℝ) by positivity]

theorem weight_step (hq : 1 < q) {w : ℝ} {t : ℕ}
    (hw : Real.exp (t * (1 / (q : ℝ)) ^ 2) ≤ w) :
    Real.exp ((t + 1 : ℕ) * (1 / (q : ℝ)) ^ 2) ≤ w / decay q := by
  let d := (1 / (q : ℝ)) ^ 2
  have he : decay q ≤ Real.exp (-d) := by
    unfold decay
    change 1 - d ≤ _
    linarith only [Real.add_one_le_exp (-d)]
  rw [le_div_iff₀ (decay_pos hq)]
  refine (mul_le_mul_of_nonneg_left he (Real.exp_pos _).le).trans ?_
  rw [← Real.exp_add, Nat.cast_add, Nat.cast_one]
  rw [show ((t : ℝ) + 1) * (1 / q) ^ 2 + -d = t * (1 / (q : ℝ)) ^ 2 by unfold d; ring]
  exact hw

/-- A fixed bin contributes the true gap. An unresolved bin contributes its mean. -/
def gapScore (q : ℕ) (y b : ℝ) : ℝ :=
  if b = 0 then
    ((1 - Grid.move q y 1 ^ 2) + (1 - Grid.move q y (-1) ^ 2)) / 2
  else 1 - Grid.move q y b ^ 2

theorem gap_conditional (y : ℝ) (k : Fin q) :
    Conditional fun δ => gapScore q y (δ k) := by
  apply Conditional.oneBin
  simp [gapScore]
  ring

theorem gap_fixed (q : ℕ) (y : ℝ) {b : ℝ} (hb : IsSign b) :
    gapScore q y b = 1 - Grid.move q y b ^ 2 := by
  rcases hb with rfl | rfl <;> simp [gapScore]

theorem gap_zero (q : ℕ) (y : ℝ) :
    gapScore q y 0 ≤ decay q * (1 - y ^ 2) := by
  simp only [gapScore, ite_true, decay]
  linarith only [Grid.gap_pair q y (s := 1) (Or.inl rfl)]

end WalshSigns.Scan.Rough
