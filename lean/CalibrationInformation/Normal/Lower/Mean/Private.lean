module

public import CalibrationInformation.Normal.Lower.Mean.Moments
import Mathlib.Tactic.Ring

/-! The private allocation at the piece mean bounds its average from below.
For each pair of columns, the absolute value of the sum of the cross
differences is at most the sum of their absolute values. The extra contribution
from the forced top tile is linear, so its mean is exact. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Mean

open Finset

private def pair (c : Vector) (j k : HighCol) : ℚ :=
  if k < j then freeAmp j * freeAmp k * |c j*a k - c k*a j| else 0

private theorem amp_nonneg : ∀ j : HighCol, 0 ≤ freeAmp j := by decide +kernel

private theorem pair_le (n : ℕ) (c : Fin n → Vector) (m : Vector)
    (hm : ∀ j, ∑ i, c i j = n*m j) (j k : HighCol) :
    n*pair m j k ≤ ∑ i, pair (c i) j k := by
  by_cases h : k < j
  · simp only [pair, h, ↓reduceIte]
    have hx : (∑ i, (c i j*a k - c i k*a j)) = n*(m j*a k - m k*a j) := by
      rw [sum_sub_distrib, ← sum_mul, ← sum_mul, hm, hm]
      ring
    calc
      _ = freeAmp j*freeAmp k * |∑ i, (c i j*a k - c i k*a j)| := by
        rw [hx, abs_mul (n : ℚ), abs_of_nonneg (show (0 : ℚ) ≤ n from Nat.cast_nonneg n)]
        ring
      _ ≤ freeAmp j*freeAmp k * ∑ i, |c i j*a k - c i k*a j| :=
        mul_le_mul_of_nonneg_left (abs_sum_le_sum_abs ..)
          (mul_nonneg (amp_nonneg j) (amp_nonneg k))
      _ = _ := mul_sum ..
  · simp [pair, h]

private theorem greedy_le (n : ℕ) (c : Fin n → Vector) (m : Vector)
    (hm : ∀ j, ∑ i, c i j = n*m j) :
    n*greedyMean m ≤ ∑ i, greedyMean (c i) := by
  change n*((∑ j, ∑ k, pair m j k) / dot a freeAmp) ≤
    ∑ i, (∑ j, ∑ k, pair (c i) j k) / dot a freeAmp
  rw [← sum_div, ← mul_div_assoc]
  apply div_le_div_of_nonneg_right _ (by decide +kernel)
  calc
    _ = ∑ j, ∑ k, (n : ℚ)*pair m j k := by simp only [mul_sum]
    _ ≤ ∑ j, ∑ k, ∑ i, pair (c i) j k := sum_le_sum fun j _ ↦
      sum_le_sum fun k _ ↦ pair_le n c m hm j k
    _ = ∑ j, ∑ i, ∑ k, pair (c i) j k := sum_congr rfl fun _ _ ↦ sum_comm
    _ = _ := sum_comm

private theorem sum_dot_diff (n : ℕ) (c d : Fin n → Vector) (m z : Vector)
    (hm : ∀ j, ∑ i, c i j = n*m j) (hz : ∀ j, ∑ i, d i j = n*z j) :
    (∑ i, dot (fun j ↦ c i j - d i j) freeAmp) = n*dot (fun j ↦ m j-z j) freeAmp := by
  unfold dot
  rw [sum_comm, mul_sum]
  apply sum_congr rfl
  intro j _
  rw [← sum_mul, sum_sub_distrib, hm, hz]
  ring

theorem private_le_sum (n : ℕ) (lo hi : Fin n → Vector) (lm hm : Vector)
    (hl : ∀ j, ∑ i, linear (lo i) j = n*linear lm j)
    (hh : ∀ j, ∑ i, linear (hi i) j = n*linear hm j) :
    n*endpointPrivate lm hm ≤ ∑ i, endpointPrivate (lo i) (hi i) := by
  unfold endpointPrivate
  rw [← sum_div, ← mul_div_assoc]
  apply div_le_div_of_nonneg_right _ (by decide)
  rw [sum_add_distrib, ← mul_sum, sum_add_distrib,
    sum_dot_diff n (fun i ↦ linear (hi i)) (fun i ↦ linear (lo i)) (linear hm) (linear lm) hh hl]
  calc
    _ = 75*(n*greedyMean (linear hm) + n*greedyMean (linear lm)) +
        n*dot (fun j ↦ linear hm j - linear lm j) freeAmp := by ring
    _ ≤ _ := add_le_add
      (mul_le_mul_of_nonneg_left (add_le_add (greedy_le n (linear ∘ hi) _ hh)
        (greedy_le n (linear ∘ lo) _ hl)) (by decide)) le_rfl

end CalibrationInformation.Normal.Lower.Mean
