module

public import CalibrationInformation.Necessary.Rows
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

/-! Dot products in the 53 active rows, followed by the difference of the two
squared losses. The quadratic terms in the target cancel before summing the
digits. This gives the exact common remainder, including the digit biases. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

set_option exponentiation.threshold 1200

def activeTarget (second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Column) : ℚ :=
  driveTarget a j + localWeight a * localInput second r w a j

def activeLoss (on second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Column) : ℚ :=
  (activeTarget second r w a j - driveDecoded on a j)^2

def tileActiveLoss (on second : Bool) (r : ℕ) (w : Word) : ℚ :=
  ∑ i : ActiveRow, ∑ j : Column, activeLoss on second r w (activeKind i) j

def fixedChange (a : Local) (j : Column) : ℚ :=
  (driveTarget a j - driveDecoded false a j)^2 - (driveTarget a j - driveDecoded true a j)^2

def fixedRow (a : Local) : ℚ :=
  14 * fixedChange a (.inl 0) + 18 * fixedChange a (.inr 0)

def coefficient (a : Local) : ℚ := 2 * shift a * localWeight a

def collected (f : Local → ℚ) : ℚ :=
  f .L + f .M + f .N + f .P + f .Q + 48 * f .T

def remainder : ℚ :=
  collected fixedRow + coefficient .P * biasSum 16 16 + coefficient .Q * biasSum 112 3

theorem remainder_bound : |remainder| < 5 * K := by decide +kernel

theorem active_copies (f : Local → ℚ) : (∑ r : ActiveRow, f (activeKind r)) = collected f := by
  rw [Fintype.sum_sum_type]
  simp only [activeKind, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  simp [Fin.sum_univ_succ, collected]
  ring

private theorem entry_gain (second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Column) :
    activeLoss false second r w a j - activeLoss true second r w a j =
      fixedChange a j + coefficient a * localInput second r w a j := by
  have h : (driveDecoded true a j - driveDecoded false a j) * localInput second r w a j =
      shift a * localInput second r w a j := by
    rw [drive_difference]
    cases hd : driven a j
    · simp [undriven_input second r w a j hd]
    · simp
  unfold activeLoss activeTarget fixedChange coefficient
  linear_combination 2 * localWeight a * h

private theorem fixed_row_sum (a : Local) : (∑ j : Column, fixedChange a j) = fixedRow a := by
  have hlow (j : Fin 14) : fixedChange a (.inl j) = fixedChange a (.inl 0) := by cases a <;> rfl
  have hhigh (j : Fin 18) : fixedChange a (.inr j) = fixedChange a (.inr 0) := by cases a <;> rfl
  rw [Fintype.sum_sum_type]
  simp only [hlow, hhigh, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, fixedRow]
  norm_num

def localTotal (second : Bool) (r : ℕ) (w : Word) : Local → ℚ
  | .L => (2 : ℚ)^(-133 : ℤ) * w.A
  | .M => (2 : ℚ)^(-133 : ℤ) * w.B
  | .N => (2 : ℚ)^(-133 : ℤ) * w.C
  | .P => biasSum 16 16 + 2^16 * w.D
  | .Q => biasSum 112 3 + 2^112 * w.F
  | .T => orderInput second r

theorem local_total (second : Bool) (r : ℕ) (w : Word) (a : Local) :
    (∑ j : Column, localInput second r w a j) = localTotal second r w a := by
  rw [Fintype.sum_sum_type]
  cases a <;> simp only [localInput, localTotal, sum_const_zero, add_zero, zero_add]
  · exact sum_placed _ _ _ _ (w.A_lt.trans_le (by decide))
  · exact sum_placed _ _ _ _ (w.B_lt.trans_le (by decide))
  · exact sum_placed _ _ _ _ w.C_lt
  · exact sum_biased _ 16 16 (by decide) w.D_lt
  · exact sum_biased _ 112 3 (by decide) (w.F_lt.trans_le (by decide))
  · simp

private theorem row_gain (second : Bool) (r : ℕ) (w : Word) (a : Local) :
    ∑ j : Column, (activeLoss false second r w a j - activeLoss true second r w a j) =
      fixedRow a + coefficient a * localTotal second r w a := by
  simp only [entry_gain, sum_add_distrib, fixed_row_sum, ← mul_sum, local_total]

/-- The gain of switching an entire physical tile, in the two orders used by
the family. The word fields enter through the matrix dot products. -/
theorem tile_gain (second : Bool) (r : ℕ) (w : Word) :
    tileActiveLoss false second r w - tileActiveLoss true second r w =
      (if second then -(128 + (r : ℚ)) * K else 128 * K) + remainder + H w := by
  unfold tileActiveLoss
  rw [← sum_sub_distrib]
  simp only [← sum_sub_distrib, row_gain]
  rw [active_copies (fun a ↦ fixedRow a + coefficient a * localTotal second r w a)]
  have hl : (w.A : ℚ) + 2^108 * w.B = w.1.val := by exact_mod_cast w.low_parts
  have hh : (w.C : ℚ) + 2^144 * (w.D + 2^112 * w.F) = w.2.val := by exact_mod_cast w.high_parts
  rw [H_parts, ← hl, ← hh]
  cases second <;>
    norm_num [remainder, collected, coefficient, localTotal, shift, lowRow, localWeight, η, K, orderInput] <;>
    ring

end CalibrationInformation.Necessary
