module

public import CalibrationInformation.Payload.Native.Cell

import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Equality of residuals on the two lattices. The target uses BF16 operands.
The approximation uses the actual rounded and clipped fields for the recipe. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Payload.Native

open Finset

open Necessary

variable {k : ℕ}

def residual (w x : Row k) (b : Bool) : ℚ :=
  (∑ i, values w i * values x i) -
    ∑ i, atCode (encode (if b then 7 else 8) 7 (values w)) i *
      atCode (encode 127 127 (values x)) i

private theorem scale_product (a b : ℤ) (n : ℕ) :
    ((a * b : ℤ) : ℚ)/2^(n+n) = ((a:ℚ)/2^n)*((b:ℚ)/2^n) := by
  rw [Int.cast_mul,pow_add,div_mul_div_comm]

private theorem target_eq (w x : Row k) :
    ((cell w x).target : ℚ)/2^266 = ∑ i, values w i * values x i := by
  rw [Cell.target,Int.cast_sum,div_eq_mul_inv,sum_mul]
  apply sum_congr rfl
  intro i _
  simp only [values,raw_value]
  rw [← div_eq_mul_inv]
  exact scale_product _ _ 133

private theorem decoded_eq (w x : Row k) (d : ℕ) :
    ((∑ i, quant d 7 w i * quant 127 127 x i : ℤ) : ℚ)/2^48 =
      ∑ i, atCode (encode d 7 (values w)) i * atCode (encode 127 127 (values x)) i := by
  rw [Int.cast_sum,div_eq_mul_inv,sum_mul]
  apply sum_congr rfl
  intro i _
  rw [quant_value,quant_value]
  rw [← div_eq_mul_inv]
  exact scale_product _ _ 24

theorem cell_residual (w x : Row k) (b : Bool) : (cell w x).residual b = residual w x b := by
  rw [Cell.residual, residual,target_eq]
  cases b
  · exact congrArg (_ - ·) (decoded_eq w x 8)
  · exact congrArg (_ - ·) (decoded_eq w x 7)

end CalibrationInformation.Payload.Native
