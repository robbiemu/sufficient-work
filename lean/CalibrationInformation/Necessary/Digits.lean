module

public import CalibrationInformation.Necessary.Format
public import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! The same little-endian digit lemma controls the five gain words and the
519-bit dot-product target in the spare row. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

def digit (z width j : ℕ) := z / (2 ^ width) ^ j % 2 ^ width
def piece (z width j : ℕ) := digit z width j * (2 ^ width) ^ j

theorem digit_lt (z width j : ℕ) : digit z width j < 2 ^ width := Nat.mod_lt _ (by positivity)

theorem piece_le (z width j : ℕ) : piece z width j ≤ z :=
  (Nat.mul_le_mul_right _ (Nat.mod_le _ _)).trans (Nat.div_mul_le_self _ _)

private theorem reconstruct_tail (z width n : ℕ) :
    ∑ j ∈ range n, piece z width j + (z / (2 ^ width) ^ n) * (2 ^ width) ^ n = z := by
  induction n with
  | zero => simp
  | succ n ih =>
    let b := 2 ^ width
    calc
      _ = (∑ j ∈ range n, piece z width j) +
          (z / b ^ n % b + b * (z / b ^ n / b)) * b ^ n := by
        rw [sum_range_succ, pow_succ, ← Nat.div_div_eq_div_mul]
        dsimp only [piece, digit, b]
        ring
      _ = _ := by rw [Nat.mod_add_div]; exact ih

theorem reconstruct (z width n : ℕ) (h : z < (2 ^ width) ^ n) :
    ∑ j : Fin n, piece z width j = z := by
  rw [Fin.sum_univ_eq_sum_range]
  simpa only [Nat.div_eq_of_lt h, zero_mul, add_zero] using reconstruct_tail z width n

/-- The rational input with the specified least bit before its digit shift. -/
def placed (z width j : ℕ) (e : ℤ) : ℚ :=
  (digit z width j : ℚ) * (2 : ℚ) ^ (e + (width * j : ℕ))

theorem placed_eq (z width j : ℕ) (e : ℤ) :
    placed z width j e = (2 : ℚ) ^ e * (piece z width j : ℚ) := by
  rw [placed, zpow_add₀ (by norm_num : (2 : ℚ) ≠ 0), zpow_natCast, pow_mul]
  simp only [piece, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]
  ring

theorem placed_nonneg (z width j : ℕ) (e : ℤ) : 0 ≤ placed z width j e := by
  rw [placed_eq]
  exact mul_nonneg (zpow_pos (by norm_num : 0 < (2 : ℚ)) _).le (Nat.cast_nonneg _)

theorem placed_le (z width j : ℕ) (e : ℤ) :
    placed z width j e ≤ (2 : ℚ) ^ e * z := by
  rw [placed_eq]
  exact mul_le_mul_of_nonneg_left (by exact_mod_cast piece_le z width j)
    (zpow_pos (by norm_num : 0 < (2 : ℚ)) _).le

theorem sum_placed (z width n : ℕ) (e : ℤ) (h : z < (2 ^ width) ^ n) :
    ∑ j : Fin n, placed z width j e = (2 : ℚ) ^ e * z := by
  simp_rw [placed_eq]
  rw [← mul_sum, ← Nat.cast_sum, reconstruct z width n h]

end CalibrationInformation.Necessary
