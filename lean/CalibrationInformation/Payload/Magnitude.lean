module

public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Card
public import Mathlib.Data.Int.Order.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-! Strict magnitude bounds for the fixed-width integer representation in Theorem 1. -/

@[expose] public section

namespace CalibrationInformation.Payload

open Finset

/-- Magnitude strictly below a power of two. A signed word will need another bit. -/
def Fits (w : ℕ) (x : ℤ) : Prop := |x| < 2 ^ w

namespace Fits

variable {w v : ℕ} {x y : ℤ}

theorem zero (w : ℕ) : Fits w 0 := by
  unfold Fits
  rw [abs_zero]
  positivity

theorem widen (hx : Fits w x) (h : w ≤ v) : Fits v x :=
  lt_of_lt_of_le hx (pow_le_pow_right₀ (by decide : (1 : ℤ) ≤ 2) h)

theorem prod (hx : Fits w x) (hy : Fits v y) : Fits (w + v) (x * y) := by
  rw [Fits, abs_mul, pow_add]
  exact mul_lt_mul_of_nonneg hx hy (abs_nonneg _) (abs_nonneg _)

theorem shift (hx : Fits w x) (v : ℕ) : Fits (v + w) (2 ^ v * x) := by
  rw [Fits, abs_mul, abs_of_nonneg (by positivity : (0 : ℤ) ≤ 2 ^ v), pow_add]
  exact mul_lt_mul_of_pos_left hx (by positivity)

theorem add (hx : Fits w x) (hy : Fits w y) : Fits (w + 1) (x + y) := by
  rw [Fits, pow_succ, mul_two]
  exact lt_of_le_of_lt (abs_add_le x y) (add_lt_add hx hy)

theorem sub (hx : Fits w x) (hy : Fits w y) : Fits (w + 1) (x - y) := by
  rw [Fits, pow_succ, mul_two]
  exact lt_of_le_of_lt (abs_sub x y) (add_lt_add hx hy)

theorem total {ι : Type*} {s : Finset ι} (f : ι → ℤ) (hc : s.card ≤ 2 ^ v)
    (hf : ∀ i ∈ s, Fits w (f i)) : Fits (v + w) (∑ i ∈ s, f i) := by
  rcases s.eq_empty_or_nonempty with h | h
  · rw [h, sum_empty]
    exact zero _
  rw [Fits, pow_add]
  have hcard : (s.card : ℤ) ≤ 2 ^ v := by exact_mod_cast hc
  calc
    _ ≤ ∑ i ∈ s, |f i| := abs_sum_le_sum_abs f s
    _ < ∑ _i ∈ s, (2 : ℤ) ^ w := sum_lt_sum_of_nonempty h hf
    _ = s.card * (2 : ℤ) ^ w := by rw [sum_const, nsmul_eq_mul]
    _ ≤ _ := mul_le_mul_of_nonneg_right hcard (by positivity)

end Fits

end CalibrationInformation.Payload
