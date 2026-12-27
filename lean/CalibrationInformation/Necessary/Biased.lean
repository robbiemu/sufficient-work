module

public import CalibrationInformation.Necessary.Layout
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Seven-bit digits with a fixed positive bias. In the final place a half-unit
bias preserves the BF16 range, while the least field still saturates the A8 code. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

def biasFactor (n j : ℕ) : ℚ := if j+1 = n then 1/2 else 128

def biasInput (e : ℤ) (n j : ℕ) : ℚ :=
  if j < n then biasFactor n j * (2 : ℚ) ^ (e + (7 * j : ℕ)) else 0

def biased (z : ℕ) (e : ℤ) (n j : ℕ) : ℚ :=
  if j < n then (biasFactor n j + (digit z 7 j : ℚ)) * (2 : ℚ) ^ (e + (7 * j : ℕ)) else 0

def biasSum (e : ℤ) (n : ℕ) : ℚ := ∑ j : Fin 18, biasInput e n j

private theorem prefix_sum {n N : ℕ} (h : n ≤ N) (f : ℕ → ℚ) :
    ∑ j : Fin N, (if j.val < n then f j else 0) = ∑ j : Fin n, f j := by
  rw [Fin.sum_univ_eq_sum_range (fun j ↦ if j < n then f j else 0) N,
    Fin.sum_univ_eq_sum_range f n]
  have hf : (range N).filter (fun j ↦ j < n) = range n := by
    ext j
    simp only [mem_filter, mem_range]
    omega
  rw [← sum_filter, hf]

theorem sum_biased (z : ℕ) (e : ℤ) (n : ℕ) (hn : n ≤ 18) (hz : z < (2 ^ 7) ^ n) :
    ∑ j : Fin 18, biased z e n j = biasSum e n + (2 : ℚ) ^ e * z := by
  have hh (j : ℕ) : biased z e n j =
      biasInput e n j + (if j < n then placed z 7 j e else 0) := by
    by_cases h : j < n <;> simp [biased, biasInput, placed, h, add_mul]
  simp only [hh, sum_add_distrib, biasSum]
  rw [prefix_sum hn (fun j ↦ placed z 7 j e), sum_placed _ _ _ _ hz]

private theorem bf16_leading (z : ℕ) (e : ℤ) (n j : ℕ) (hj : j + 1 < n)
    (lo : -133 ≤ e + (7*j : ℕ)) (hi : e + (7*j : ℕ) ≤ 120) :
    BF16 (biased z e n j) := by
  have hd := digit_lt z 7 j
  have h := bf16_dyadic (128 + digit z 7 j) _ (by norm_num at hd; omega) lo hi
  simpa only [biased, biasFactor, show j < n by omega, show ¬j+1 = n by omega, ↓reduceIte,
    Nat.cast_add, Nat.cast_ofNat] using h

theorem bf16_D (z j : ℕ) : BF16 (biased z 16 16 j) := by
  by_cases hj : j < 16
  · by_cases h : j + 1 < 16
    · apply bf16_leading _ _ _ _ h <;> omega
    · have he : j = 15 := by omega
      subst j
      have hd := digit_lt z 7 15
      have hw := bf16_dyadic (1 + 2 * digit z 7 15) 120 (by norm_num at hd; omega)
        (by decide) (by decide)
      convert hw using 1
      norm_num [biased, biasFactor, add_mul]
      ring
  · simpa [biased, hj] using bf16_zero

theorem bf16_F (z j : ℕ) (hz : z < 2 ^ 16) : BF16 (biased z 112 3 j) := by
  by_cases hj : j < 3
  · by_cases h : j + 1 < 3
    · apply bf16_leading _ _ _ _ h <;> omega
    · have he : j = 2 := by omega
      subst j
      have hd : digit z 7 2 < 4 := by
        apply lt_of_le_of_lt (Nat.mod_le _ _)
        apply (Nat.div_lt_iff_lt_mul (by decide)).mpr
        exact hz
      have hw := bf16_dyadic (32 + 64 * digit z 7 2) 120 (by omega) (by decide) (by decide)
      convert hw using 1
      norm_num [biased, biasFactor, add_mul]
      ring
  · simpa [biased, hj] using bf16_zero

theorem biased_large (z : ℕ) (e : ℤ) (n j : ℕ) (hj : j < n) (he : 16 ≤ e)
    (hLast : 24 ≤ e + (7 * (n-1) : ℕ)) : 2 ^ 23 ≤ biased z e n j := by
  rw [biased, ite_eq_left hj]
  have hd : 0 ≤ (digit z 7 j : ℚ) := Nat.cast_nonneg _
  have hz := mul_nonneg hd (zpow_pos (by norm_num : 0 < (2 : ℚ)) (e + (7*j : ℕ))).le
  by_cases h : j+1 = n
  · have he' : (24 : ℤ) ≤ e + (7*j : ℕ) := by omega
    have hpow := zpow_le_zpow_right₀ (by norm_num : (1 : ℚ) ≤ 2) he'
    norm_num at hpow
    rw [biasFactor, ite_eq_left h]
    push_cast at hz ⊢
    nlinarith only [hpow, hz]
  · have he' : (16 : ℤ) ≤ e + (7*j : ℕ) := by omega
    have hpow := zpow_le_zpow_right₀ (by norm_num : (1 : ℚ) ≤ 2) he'
    norm_num at hpow
    rw [biasFactor, ite_eq_right h]
    push_cast at hz ⊢
    nlinarith only [hpow, hz]

end CalibrationInformation.Necessary
