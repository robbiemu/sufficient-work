module

public import WalshSigns.Research.Pair
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The two walks use different denominators on the same closed interval.
A step from an interior point cannot pass either endpoint. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Grid

open CappedEnergy (IsSign)

def On (K : ℕ) (y : ℝ) : Prop := |y| ≤ 1 ∧ ∃ n : ℤ, y = n / (K : ℝ)

abbrev live (y : ℝ) : Prop := |y| ≠ 1

def move (K : ℕ) (y b : ℝ) : ℝ :=
  if live y then y + b / K else y

variable {K : ℕ} {y b : ℝ}

theorem on_zero (K : ℕ) : On K 0 := ⟨by simp, 0, by simp⟩

theorem On.sq_le (hy : On K y) : y ^ 2 ≤ 1 := by
  nlinarith [hy.1, abs_nonneg y, sq_abs y]

/-- At least one whole tick remains on both sides of a live point. -/
theorem On.tick (hy : On K y) (hK : 0 < K) (hl : live y) :
    |y| + 1 / (K : ℝ) ≤ 1 := by
  have hpos : 0 < (K : ℝ) := by positivity
  have hs : |y| < 1 := lt_of_le_of_ne hy.1 hl
  obtain ⟨n, rfl⟩ := hy.2
  rw [abs_div, abs_of_pos hpos, div_lt_iff₀ hpos, one_mul, ← Int.cast_abs] at hs
  have hz : |n| < (K : ℤ) := by exact_mod_cast hs
  rw [abs_div, abs_of_pos hpos, ← Int.cast_abs, ← add_div, div_le_iff₀ hpos, one_mul]
  exact_mod_cast (show |n| + 1 ≤ (K : ℤ) by omega)

theorem On.gap (hy : On K y) (hK : 0 < K) (hl : live y) :
    1 / (K : ℝ) ≤ 1 - y ^ 2 := by
  nlinarith only [hy.tick hK hl, sq_abs y, mul_le_of_le_one_right (abs_nonneg y) hy.1]

theorem On.move (hy : On K y) (hK : 0 < K) (hb : IsSign b) :
    On K (Grid.move K y b) := by
  unfold Grid.move
  split
  next hl =>
    refine ⟨(abs_add_le _ _).trans ?_, ?_⟩
    · have h : |b| = 1 := by rcases hb with rfl | rfl <;> simp
      rw [abs_div, h, abs_of_pos (show 0 < (K : ℝ) by positivity)]
      exact hy.tick hK hl
    · obtain ⟨n, rfl⟩ := hy.2
      rcases hb with rfl | rfl
      · exact ⟨n + 1, by push_cast; ring⟩
      · exact ⟨n - 1, by push_cast; ring⟩
  next => exact hy

/-- Averaging opposite proposals reduces the gap in both walks.
Frozen coordinates have zero gap and stay fixed. -/
theorem gap_pair (K : ℕ) (y : ℝ) {s : ℝ} (hs : IsSign s) :
    (1 - move K y s ^ 2) + (1 - move K y (-s) ^ 2) ≤
      2 * (1 - (1 / (K : ℝ)) ^ 2) * (1 - y ^ 2) := by
  by_cases hl : live y
  · simp only [move, ite_eq_left hl]
    rcases hs with rfl | rfl <;> simp only [neg_neg, neg_div] <;>
      linarith only [mul_nonneg (sq_nonneg (1 / (K : ℝ))) (sq_nonneg y)]
  · have he : y ^ 2 = 1 := by rw [← sq_abs, (not_not.mp hl : |y| = 1), one_pow]
    simp [move, hl, he]

theorem sign_of_frozen (hf : ¬live y) : IsSign y := by
  have : |y| = 1 := not_not.mp hf
  rcases le_total 0 y with h | h
  · exact Or.inl ((abs_of_nonneg h).symm.trans this)
  · rw [abs_of_nonpos h] at this
    exact Or.inr (by linarith)

end WalshSigns.Scan.Grid
