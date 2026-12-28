module

public import SharedAxes.Endpoint
public import SharedAxes.Replay
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The three-coordinate obstruction has first loss exactly 3/8 when the second
product stays at its floor. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

open Replay

private theorem three_diagonal :
    (inBasis (1 : Axes 3) (gram (diagonalTask ℝ))).IsDiag := by
  simp only [inBasis,gram,diagonalTask,diagonal_transpose,diagonal_mul_diagonal,
    OneMemClass.coe_one,transpose_one,Matrix.one_mul,Matrix.mul_one]
  exact isDiag_diagonal _

private theorem three_distinct :
    Function.Injective (diag (inBasis (1 : Axes 3) (gram (diagonalTask ℝ)))) := by
  intro i j
  fin_cases i <;> fin_cases j <;>
    norm_num [inBasis,gram,diagonalTask,diagonal_mul_diagonal]

private theorem three_matching (j : Block (diagonalTask ℝ)) :
    PartialMatching (inAxes 1 (proj _ j * column ℝ) 1) := by
  constructor
  · intro _ _ _ _ _
    exact Subsingleton.elim _ _
  · intro a i k hi hk
    rw [projected_rows _ _ _ three_diagonal] at hi hk
    apply three_distinct
    exact (of_ne_zero hi).trans (of_ne_zero hk).symm
where
  of_ne_zero {p : Prop} [Decidable p] {x : ℝ} (h : (if p then x else 0) ≠ 0) : p :=
    Classical.byContradiction fun hn ↦ h (ite_eq_right hn)

theorem three_cost : lower (column ℝ) (diagonalTask ℝ) = 3/8 := by
  have h := (block_eq_iff _ _ _ _).mpr three_matching
  rw [lower,← h,← split_entries _ _ _ _ three_diagonal]
  norm_num [entrySum,inAxes,pairing,column,Fin.sum_univ_three]

/-- The one-column floor is strictly below the constrained first loss. -/
theorem three_individual :
    nuclearFloor (column ℝ) = Real.sqrt 2 / 4 - 1/8 ∧ nuclearFloor (column ℝ) < 3/8 := by
  have h : pairing (column ℝ) (column ℝ) = 1/8 := by
    norm_num [pairing,column,Fin.sum_univ_three]
  have hs : ((column ℝ).toEuclideanLin.singularValues (0 : Fin 1))^2 = 1/8 := by
    rw [pairing_singular, Fin.sum_univ_one] at h
    exact h
  have he : nuclearNorm (column ℝ) = Real.sqrt 2 / 4 := by
    rw [nuclearNorm, Fin.sum_univ_one]
    apply (sq_eq_sq₀ (LinearMap.singularValues_nonneg _ _) (by positivity)).mp
    rw [hs, div_pow,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
    norm_num
  rw [nuclearFloor,h,he]
  exact ⟨rfl, by nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]⟩

theorem three_minimum : IsLeast
    (budgetValues (1 : Matrix (Fin 3) (Fin 3) ℝ) (column ℝ) (diagonalTask ℝ)
      (nuclearFloor (diagonalTask ℝ))) (3/8) := by
  have hc : Contraction (column ℝ) := by
    intro x
    norm_num [dotProduct,mulVec,Fin.sum_univ_three,column]
    nlinarith [sq_nonneg (x 0)]
  have hd : Contraction (diagonalTask ℝ) := by
    rw [contraction_iff_opNorm]
    refine Gap.op_diag zero_le_one ?_
    intro i
    fin_cases i <;> norm_num
  have h := necessary _ _ _ _ ((block_eq_iff _ _ _ _).mpr three_matching)
  let A : Matrix (Fin 3) (Fin 3) ℝ := 1
  have hf (X : Matrix (Fin 3) (Fin 3) ℝ) : A * X = X := Matrix.one_mul _
  obtain ⟨π,h₂,h₁⟩ := matching_lift (A := A) (B := column ℝ) (D := diagonalTask ℝ)
    (by simpa [A] using hc) (by simpa [A] using hd) (by simpa [A] using h)
  constructor
  · exact ⟨π,by simpa [A,three_cost] using h₁, (h₂.trans (by rw [hf])).le⟩
  · rintro r ⟨ρ,rfl,hr⟩
    have eq := le_antisymm (by simpa [A] using hr : ρ.lossTwo ≤ nuclearFloor (A * diagonalTask ℝ))
      ρ.lower_bounds.2
    simpa [A,three_cost] using fixed_lower ρ eq

end SharedAxes.Endpoint
