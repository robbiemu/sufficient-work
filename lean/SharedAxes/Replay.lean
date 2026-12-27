module

public import SharedAxes.Attainment
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases

/-! Two exact checks from the source proof: the displayed three-coordinate obstruction
and the zero-rank boundary, realized at inner width zero. -/

@[expose] public section

namespace SharedAxes.Replay

open Matrix

def column (𝕜 : Type*) [Field 𝕜] : Matrix (Fin 3) (Fin 1) 𝕜 :=
  Matrix.of fun i _ ↦ (![1 / 4, 0, -(1 / 4)] : Fin 3 → 𝕜) i

def diagonalTask (𝕜 : Type*) [Field 𝕜] : Matrix (Fin 3) (Fin 3) 𝕜 :=
  diagonal ![1, 1 / 2, 1 / 4]

def fixtureCommutator (𝕜 : Type*) [Field 𝕜] : Matrix (Fin 3) (Fin 3) 𝕜 :=
  let H := column 𝕜 * (column 𝕜)ᵀ
  let J := diagonalTask 𝕜 * (diagonalTask 𝕜)ᵀ
  H * J - J * H

/-- All nine rational coefficients match the independent hand calculation. -/
theorem rational_commutator :
    fixtureCommutator ℚ = !![0, 0, 15 / 256; 0, 0, 0; -(15 / 256), 0, 0] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [fixtureCommutator, column, diagonalTask, Matrix.mul_apply, Fin.sum_univ_three,
      Fin.sum_univ_one, Matrix.diagonal_apply, Function.swap]

/-- The positive off-diagonal commutator coefficient rules out a pair of floor losses. -/
theorem fixture_no_joint_attainment :
    ¬ ∃ π : Policy (1 : Matrix (Fin 3) (Fin 3) ℝ) (column ℝ) (diagonalTask ℝ),
      π.lossOne = nuclearFloor (column ℝ) ∧ π.lossTwo = nuclearFloor (diagonalTask ℝ) := by
  rintro ⟨π, h₁, h₂⟩
  have hc := π.commute_of_attains (by simpa using h₁) (by simpa using h₂)
  simp only [Matrix.one_mul] at hc
  have he := congrArg (fun M : Matrix (Fin 3) (Fin 3) ℝ ↦ M 0 2) hc.eq
  norm_num [gram, column, diagonalTask, Matrix.mul_apply, Fin.sum_univ_three,
    Fin.sum_univ_one, Matrix.diagonal_apply, Function.swap] at he

/-- Width zero is a valid supplied instance. The attaining policy has both losses exactly zero. -/
theorem zero_width_attains :
    ∃ π : Policy (0 : Matrix (Fin 2) (Fin 0) ℝ) (0 : Matrix (Fin 0) (Fin 1) ℝ)
      (0 : Matrix (Fin 0) (Fin 1) ℝ), π.lossOne = 0 ∧ π.lossTwo = 0 := by
  have hzero : Contraction (0 : Matrix (Fin 2) (Fin 1) ℝ) := by
    intro x
    simp [dotProduct, mul_self_nonneg]
  have hf : nuclearFloor (0 : Matrix (Fin 2) (Fin 1) ℝ) = 0 := by
    simp [nuclearFloor, pairing, nuclearNorm, LinearMap.singularValues_zero]
  have h := (simultaneous_floors_iff (0 : Matrix (Fin 2) (Fin 0) ℝ)
    (0 : Matrix (Fin 0) (Fin 1) ℝ) (0 : Matrix (Fin 0) (Fin 1) ℝ)
    (by simpa using hzero) (by simpa using hzero)).mpr (Commute.refl _)
  simpa only [Matrix.zero_mul, hf] using h

end SharedAxes.Replay
