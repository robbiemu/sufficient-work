module

public import CalibrationInformation.Normal.Bank.Physical
public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Rat.BigOperators

/-! Exact real matrix products of the represented weights and activations. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

noncomputable def realFrobeniusLoss (y : RationalBatch) (s : Finset Tile) : ℝ :=
  ∑ r : Fin 4864, let i := (globalRow.symm r).1
                  let w := weightMatrix r
                  ∑ c : Col,
                    ((∑ p, (w p : ℝ) * (y c p : ℝ)) -
                      ∑ p, (Necessary.atCode (Necessary.encode (divisor (decide (i ∈ s))) 7 w) p : ℝ) *
                        (Necessary.atCode (Necessary.encode 127 127 (y c)) p : ℝ))^2

private theorem matrix_row (r : Fin 4864) : weightMatrix r =
    weight (globalRow.symm r).1 (globalRow.symm r).2 := rfl

theorem real_frobenius (y : RationalBatch) (s : Finset Tile) :
    (frobeniusLoss y s : ℝ) = realFrobeniusLoss y s := by
  simp only [frobeniusLoss, realFrobeniusLoss, originalProduct, decodedProduct, matrix_row,
    Rat.cast_sum, pow_two, Rat.cast_sub, Rat.cast_mul]

theorem physical_real_loss (t : Bool) {x : Batch} (h : Consistent t x) (s : Finset Tile) :
    realFrobeniusLoss (represented x) s = (lossValue (maskLoss t x s) : ℝ) := by
  rw [← real_frobenius, physical_loss t h]

end CalibrationInformation.Normal
