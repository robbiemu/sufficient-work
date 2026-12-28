module

public import SharedAxes.Gap.Commutator
public import SharedAxes.Gap.OffDiagonal
public import SharedAxes.Policy
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Charge the off-diagonal nuclear norm to the actual excess risk, column by column. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

theorem nuclear_columns (C : Matrix (Fin m) (Fin n) ℝ) :
    nuclearNorm C ≤ ∑ j, len (C.col j) := by
  obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual C
  rw [← h,pairing,sum_comm]
  apply sum_le_sum
  intro j _
  exact (dot_bound (W.col j) (C.col j)).trans <|
    mul_le_of_le_one_left (len_nn _) ((op_column W j).trans ((contraction_iff_opNorm W).mp hW))

theorem off_gram (C : Matrix (Fin m) (Fin n) ℝ) :
    off (gram C) = ∑ j, cross (C.col j) := by
  ext i k
  by_cases h : i = k
  · subst k
    simp [off,cross,Matrix.sum_apply,vecMulVec_apply]
  · simp [gram,off,cross,Matrix.sum_apply,h,Matrix.mul_apply,vecMulVec_apply]

theorem off_bound (C : Matrix (Fin m) (Fin n) ℝ) :
    beta * nuclearNorm (off (gram C)) ≤ op C * (entrySum C - nuclearNorm C) := by
  rw [off_gram]
  refine (mul_le_mul_of_nonneg_left (nuclear_sum_le _ _) beta_pos.le).trans ?_
  rw [mul_sum]
  calc
    _ ≤ ∑ j, op C * (l1 (C.col j) - len (C.col j)) :=
        sum_le_sum fun j _ ↦ (column_estimate _).trans
          (mul_le_mul_of_nonneg_right (op_column C j) (sub_nonneg.mpr (len_le_l1 _)))
    _ = op C * (entrySum C - ∑ j, len (C.col j)) := by
        rw [← mul_sum,sum_sub_distrib,entrySum,sum_comm]
        rfl
    _ ≤ _ := mul_le_mul_of_nonneg_left (sub_le_sub_left (nuclear_columns C) _) (op_nn C)

theorem off_excess (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n)
    (d : ℝ) (bound : GaugeFloors.Stochastic.entrywiseVarianceFloor (inAxes P C Q) ≤ d) :
    beta * nuclearNorm (off (inBasis P (gram C))) ≤ op C * (d - nuclearFloor C) := by
  have h := off_bound (inAxes P C Q)
  rw [gram_inAxes,op_inAxes,nuclear_inAxes] at h
  rw [entryFloor_inAxes] at bound
  unfold nuclearFloor
  exact h.trans (mul_le_mul_of_nonneg_left (by linarith) (op_nn _))

variable [NeZero m]

/-- The sharp price inequality before taking any expectations over public modes. -/
theorem price_nuclear {a b : ℕ} {A : Matrix (Fin m) (Fin k) ℝ}
    {B : Matrix (Fin k) (Fin a) ℝ} {D : Matrix (Fin k) (Fin b) ℝ} (π : Policy A B D) :
    beta * nuclearNorm (bracket (gram (A*B)) (gram (A*D))) ≤
      op (A*B) * width (A*D) * (π.lossOne - nuclearFloor (A*B)) +
      op (A*D) * width (A*B) * (π.lossTwo - nuclearFloor (A*D)) := by
  have h₁ := off_excess π.output (A*B) π.rightOne π.lossOne
    (entryFloor_le_coupledRisk _ _ _ π.meanOne)
  have h₂ := off_excess π.output (A*D) π.rightTwo π.lossTwo
    (entryFloor_le_coupledRisk _ _ _ π.meanTwo)
  refine (mul_le_mul_of_nonneg_left (commutator _ _ π.output) beta_pos.le).trans ?_
  linarith only [mul_le_mul_of_nonneg_left h₁ (width_nn (A*D)),
    mul_le_mul_of_nonneg_left h₂ (width_nn (A*B))]

end SharedAxes.Gap
