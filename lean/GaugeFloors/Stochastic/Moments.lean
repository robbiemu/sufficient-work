module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Integer slack and the exact first moment under independent factor draws. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open Matrix FixedGridQuantization

def alt (M : Plane ℝ) : ℝ := M 0 0 - M 0 1 - M 1 0 + M 1 1

private theorem integer_slack (z : ℤ) : (0 : ℝ) ≤ (z : ℝ)^2 - z ∧
    -2*(z : ℝ) ≤ (z : ℝ)^2 - z := by
  have ints (w : ℤ) : w ≤ w^2 := by
    by_cases hw : 0 < w
    · have h : 1 ≤ w := by omega
      nlinarith [mul_nonneg (sub_nonneg.mpr h) hw.le]
    · exact (le_of_not_gt hw).trans (sq_nonneg _)
  constructor
  · exact sub_nonneg.mpr (by exact_mod_cast ints z)
  · have h : -(z : ℝ) ≤ (z : ℝ)^2 := by exact_mod_cast (by simpa using ints (-z))
    linarith

/-- Integer alternatives cost at least their squared-error linearization, with
an extra correction at any chosen entry of the mean. -/
theorem integerLossBounds (t : ℝ) (Z : Plane ℤ) :
    let M := Z.map (Int.cast : ℤ → ℝ)
    let base := 1 + (1-2*t)^2 - (1-2*t) * alt M
    base ≤ matrixLoss (ray t) M ∧
      ∀ i j, base - 2 * M i j ≤ matrixLoss (ray t) M := by
  dsimp only
  have a := integer_slack (Z 0 0)
  have b := integer_slack (Z 0 1)
  have c := integer_slack (Z 1 0)
  have d := integer_slack (Z 1 1)
  simp [matrixLoss, ray, alt, Fin.sum_univ_two]
  exact ⟨by linarith, ⟨⟨by linarith,by linarith⟩,⟨by linarith,by linarith⟩⟩⟩

variable {Ω Λ : Type*} [Fintype Ω] [Fintype Λ] {μ : Law Ω} {ν : Law Λ}
  {X Y : Plane ℝ} (U : Rounding μ X) (V : Rounding ν Y)

theorem outputMean (i j : Fin 2) :
    μ.expect (fun a ↦ ν.expect (fun b ↦ (((U.code a * V.code b) i j : ℤ) : ℝ))) =
      (X.map clip * Y.map clip) i j := by
  simp only [Matrix.mul_apply, Fin.sum_univ_two, Int.cast_add, Int.cast_mul]
  simp_rw [ν.expect_add, ν.expect_smul, V.marginal, μ.expect_add]
  simp only [Matrix.map_apply]
  congr 1 <;> simp_rw [mul_comm (U.code _ _ _ : ℝ) _, μ.expect_smul, U.marginal] <;> ring

private theorem linearMean (t : ℝ) :
    μ.expect (fun a ↦ ν.expect (fun b ↦
      1+(1-2*t)^2-(1-2*t)*alt ((U.code a * V.code b).map Int.cast))) =
      1+(1-2*t)^2-(1-2*t)*alt (X.map clip * Y.map clip) := by
  simp only [alt, Matrix.map_apply]
  simp_rw [ν.expect_sub, ν.expect_const, ν.expect_smul, ν.expect_add, ν.expect_sub,
    μ.expect_sub, μ.expect_const, μ.expect_smul, μ.expect_add, μ.expect_sub, outputMean]

/-- Bounds against the *original* real target hold for every exact gauge. The
single-entry correction follows from both integer inequalities z² ≥ z and z² ≥ −z. -/
theorem independentLossBounds (t : ℝ) :
    let M := X.map clip * Y.map clip
    let base := 1+(1-2*t)^2-(1-2*t)*alt M
    base ≤ independentRisk (ray t) U V ∧
      ∀ i j, base - 2*M i j ≤ independentRisk (ray t) U V := by
  dsimp only
  constructor
  · rw [← linearMean U V t]
    exact μ.expect_mono (fun a ↦ ν.expect_mono (fun b ↦ (integerLossBounds t _).1))
  · intro i j
    have bound := μ.expect_mono (fun a ↦ ν.expect_mono (fun b ↦
      (integerLossBounds t (U.code a * V.code b)).2 i j))
    simp_rw [ν.expect_sub (fun b ↦ 1 + (1-2*t)^2 - _) (fun b ↦ 2 * _), ν.expect_smul,
      μ.expect_sub, μ.expect_smul, linearMean, Matrix.map_apply, outputMean] at bound
    exact bound

end GaugeFloors.Stochastic
