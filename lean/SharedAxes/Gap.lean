module

public import SharedAxes.Gap.Sharp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The sharp commutator constants. fixed_price and conditional_price
apply before and after mixing. A single supplied pair prevents any increase. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

/-- Universality over all dimensions, fixed supplied factors and admissible fixed modes.
The same two bounds under arbitrary conditional mixtures are in `conditional_price`. -/
def Universal (f : {r : ℕ} → Matrix (Fin r) (Fin r) ℝ → ℝ) (c : ℝ) : Prop :=
  ∀ {m k a b : ℕ} [NeZero m] {A : Matrix (Fin m) (Fin k) ℝ}
    {B : Matrix (Fin k) (Fin a) ℝ} {D : Matrix (Fin k) (Fin b) ℝ},
    Contraction (A*B) → Contraction (A*D) → ∀ π : Policy A B D,
      c * f (bracket (gram (A*B)) (gram (A*D))) ≤ cost (A*B) (A*D) π.lossOne π.lossTwo

private theorem upper_example {f : {r : ℕ} → Matrix (Fin r) (Fin r) ℝ → ℝ} {c : ℝ}
    (h : Universal f c) : c * f Example.skew ≤ beta := by
  obtain ⟨π,_,_,hc⟩ := Example.example_cost
  have hf := (unit_line _ Example.first_unit).1
  have hs := (unit_line _ Example.second_unit).1
  have hb := h (by simpa using hf) (by simpa using hs) π
  simpa only [Matrix.one_mul,Example.skew_eq,hc] using hb

theorem sharp_constants :
    IsGreatest {c | Universal (fun M ↦ nuclearNorm M) c} (Real.sqrt 2 - 1) ∧
    IsGreatest {c | Universal (fun M ↦ frobenius M) c} (2 - Real.sqrt 2) := by
  constructor
  · constructor
    · intro m k a b _ A B D _ _ π
      exact (fixed_price π).1
    · intro c h
      have hb := upper_example (f := fun M ↦ nuclearNorm M) (c := c) h
      rwa [Example.skew_nuclear,mul_one] at hb
  · constructor
    · intro m k a b _ A B D _ _ π
      exact (fixed_price π).2
    · intro c h
      have hb := upper_example (f := fun M ↦ frobenius M) (c := c) h
      rw [Example.skew_frobenius] at hb
      apply le_of_mul_le_mul_right _ (by positivity : 0 < Real.sqrt 2 / 2)
      exact hb.trans_eq (by unfold beta; nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)])

end SharedAxes.Gap
