module

public import FixedGridQuantization.Channels
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases

/-! Coordinates, products, rounding, and loss for a fixed two-dimensional external basis. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

abbrev Mat₂ := Matrix (Fin 2) (Fin 2) ℝ

theorem mul_two (a b c d e f g h : ℝ) :
    (!![a, b; c, d] : Mat₂) * !![e, f; g, h] =
      !![a*e + b*g, a*f + b*h; c*e + d*g, c*f + d*h] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]

theorem round_two (a b c d : ℝ) :
    roundMatrix (!![a, b; c, d] : Mat₂) =
      !![ternary a, ternary b; ternary c, ternary d] := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

theorem loss_two (a b c d x y z w : ℝ) :
    matrixLoss (!![a, b; c, d] : Mat₂) !![x, y; z, w] =
      (a-x)^2 + (b-y)^2 + ((c-z)^2 + (d-w)^2) := by
  simp [matrixLoss, Fin.sum_univ_two]

theorem eta_two (M : Mat₂) : !![M 0 0, M 0 1; M 1 0, M 1 1] = M := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

theorem maximum_two : allMaximum (Fin 2) = (!![2, 2; 2, 2] : Mat₂) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [allMaximum]

/-- Loss sets for the two manuscript minima. -/
noncomputable def alphabetLosses (K : Mat₂) : Set ℝ :=
  matrixLoss K '' {Z | ProductAlphabet (k := Fin 2) Z}

noncomputable def attainableLosses (K : Mat₂) : Set ℝ :=
  matrixLoss K '' {Z | Attainable K Z}

end FixedGridQuantization.Coupled
