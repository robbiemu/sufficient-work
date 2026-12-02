module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! The six-atom product law from the manuscript, with nested endpoint choices
in the first row of the left factor. -/

@[expose] public section

namespace GaugeFloors.Stochastic.Nested

open Matrix FixedGridQuantization

noncomputable def X : Plane ℝ := !![49/95,-17/95;1,-1]
noncomputable def Y : Plane ℝ := !![23/16,1;1,7/16]

theorem exactFactors : X * Y = ray (7/16) := by
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [X, Y, ray, Matrix.mul_apply, Fin.sum_univ_two]

noncomputable def left : Law (Fin 3) where
  mass := ![17/95,32/95,46/95]
  nonneg := by intro a; fin_cases a <;> norm_num
  total := by norm_num [Fin.sum_univ_succ]

noncomputable def right : Law (Fin 2) where
  mass := ![9/16,7/16]
  nonneg := by intro a; fin_cases a <;> norm_num
  total := by norm_num [Fin.sum_univ_two]

def leftCode : Fin 3 → Plane ℤ :=
  ![!![1,-1;1,-1], !![1,0;1,-1], !![0,0;1,-1]]

def rightCode : Fin 2 → Plane ℤ := ![!![1,1;1,0], !![1,1;1,1]]

noncomputable def U : Rounding left X where
  code := leftCode
  adjacent := by
    intro a i j
    fin_cases a <;> fin_cases i <;> fin_cases j <;> norm_num [leftCode, X, Adjacent]
  marginal := by
    intro i j
    fin_cases i <;> fin_cases j <;>
      norm_num [Law.expect, left, leftCode, X, clip, Fin.sum_univ_succ]

noncomputable def V : Rounding right Y where
  code := rightCode
  adjacent := by
    intro a i j
    fin_cases a <;> fin_cases i <;> fin_cases j <;> norm_num [rightCode, Y, Adjacent]
  marginal := by
    intro i j
    fin_cases i <;> fin_cases j <;>
      norm_num [Law.expect, right, rightCode, Y, clip, Fin.sum_univ_two]

/-- The actual clipped product law has smaller risk at 7/16 than the limiting
large-gauge construction. -/
theorem risk : independentRisk (ray (7/16)) U V = 91/95 ∧
    (91/95 : ℝ) < 553/576 ∧
    (4 * (7/16 : ℝ)^2 + 2 * (1-2*(7/16)) * (7/16) / (1-7/16)) = 553/576 := by
  norm_num [independentRisk, Law.expect, cost, matrixLoss, ray, U, V, left, right,
    leftCode, rightCode, Matrix.mul_apply, Fin.sum_univ_succ]

theorem attainableRisk : 91/95 ∈ IndependentValues (ray (7/16)) false :=
  ⟨X, Y, exactFactors, _, _, inferInstance, inferInstance, left, right, U, V, by simp, risk.1⟩

end GaugeFloors.Stochastic.Nested
