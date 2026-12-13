module

public import KVReads.Li.Weight.Run

/-! # The rational interval bought for each queried weight

Both endpoints come from a single charged evaluation. In particular
the reader can decide a comparison using an outward interval even when
the exact weight is on a dyadic boundary. -/

@[expose] public section

namespace KVReads.Li.Weight

open Halfspace.Coefficient

/-- Endpoints in units of the output grid, sharing the same computation. -/
def interval (δ : ℚ) (p : ℕ) : ℚ × ℚ :=
  let x := lower δ p
  (x / (2:ℚ)^p, (x + 2) / (2:ℚ)^p)

theorem nonneg (δ : ℚ) (p : ℕ) : 0 ≤ (interval δ p).1 := by
  change 0 ≤ (lower δ p:ℚ) / 2^p
  positivity

theorem enclosure {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) :
    ((interval δ p).1:ℝ) ≤ exactWeight δ ∧
      exactWeight δ ≤ ((interval δ p).2:ℝ) := by
  obtain ⟨hl,hu⟩ := lower_bounds hδ p
  dsimp only [interval]
  push_cast
  rw [add_div]
  exact ⟨hl, sub_le_iff_le_add'.mp hu⟩

theorem interval_width (δ : ℚ) (p : ℕ) :
    (interval δ p).2 - (interval δ p).1 = 2 / (2:ℚ)^p := by
  dsimp only [interval]
  rw [← sub_div, add_sub_cancel_left]

theorem upper_bounds {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) :
    exactWeight δ ≤ ((lower δ p:ℝ) + 2) / 2^p ∧
      ((lower δ p:ℝ) + 2) / 2^p ≤ exactWeight δ + 2 / 2^p := by
  rw [add_div]
  obtain ⟨hl,hu⟩ := lower_bounds hδ p
  exact ⟨sub_le_iff_le_add'.mp hu, add_le_add_left hl _⟩

theorem size_of_bound {a u : ℕ} (ha : a ≤ 2^u) : a.size ≤ u+1 :=
  Nat.size_le.mpr (ha.trans_lt (Nat.pow_lt_pow_right (by decide) (Nat.lt_succ_self u)))

/-- Charging by a fixed polynomial also includes the unoccupied tail. -/
theorem polynomial_fee {δ : ℚ} {p w : ℕ} (hw : frame δ p ≤ w) :
    (run δ p).2 ≤ 1024 * (w+1)^6 := by
  refine (run_work hw).trans ?_
  unfold arithmeticCap taylorCap
  ring_nf
  omega

theorem frame_bound {δ : ℚ} {b : ℕ} (hn : δ.num.natAbs ≤ 2^(514*b+8))
    (hd : δ.den ≤ 2^(512*b)) (p : ℕ) : frame δ p ≤ 1538*b + 3*p + 31 := by
  have := size_of_bound hn
  have := size_of_bound hd
  unfold frame
  omega

end KVReads.Li.Weight
