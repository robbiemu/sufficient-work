module

public import CalibrationInformation.Necessary.OffsetSpec
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! A 519-bit integer is a dot product in the spare row. The first 400 bits
occupy 50 byte coordinates. Seventeen pairs with opposite weights realize
the remaining 119 bits and cancel in every decoded product. -/

@[expose] public section

namespace CalibrationInformation.Necessary.OffsetFields

open Finset

set_option exponentiation.threshold 1200

abbrev Root := Fin (2 ^ 519)
def lo (b : Root) := b.val % 2 ^ 400
def hi (b : Root) := b.val / 2 ^ 400

def lowE (j : Fin 50) : ℤ := -266 + (8 * j.val : ℕ)
def lowS (j : Fin 50) : ℤ := min 127 (lowE j + 133)
def highE (j : Fin 17) : ℤ := 134 + (7 * j.val : ℕ)
def highS (j : Fin 17) : ℤ := min 127 (highE j - 16)

private theorem low_bounds (j : Fin 50) :
    -133 ≤ lowS j ∧ lowS j ≤ 127 ∧ -133 ≤ lowE j - lowS j ∧ lowE j - lowS j ≤ 0 := by
  unfold lowS lowE
  omega

private theorem high_bounds (j : Fin 17) :
    -133 ≤ highS j ∧ highS j ≤ 127 ∧ 16 ≤ highE j - highS j ∧ highE j - highS j ≤ 120 := by
  unfold highS highE
  omega

def weight : OffsetSite → ℚ
  | .inl j => (2 : ℚ) ^ lowS j
  | .inr (j, neg) => if neg then -((2 : ℚ) ^ highS j) else (2 : ℚ) ^ highS j

def mantissa (b : Root) (j : Fin 17) (neg : Bool) : ℕ :=
  if neg then 128 else 128 + digit (hi b) 7 j

private theorem mantissa_bounds (b : Root) (j : Fin 17) (neg : Bool) :
    128 ≤ mantissa b j neg ∧ mantissa b j neg < 256 := by
  have h := digit_lt (hi b) 7 j
  norm_num at h
  cases neg <;> simp [mantissa]
  omega

def rootInput (b : Root) : OffsetSite → ℚ
  | .inl j => (digit (lo b) 8 j : ℚ) * (2 : ℚ) ^ (lowE j - lowS j)
  | .inr (j, neg) => (mantissa b j neg : ℚ) * (2 : ℚ) ^ (highE j - highS j)

theorem weight_bf (p : OffsetSite) : BF16 (weight p) := by
  rcases p with j | ⟨j, neg⟩
  · exact bf16_pow _ (low_bounds j).1 (low_bounds j).2.1
  · have h := bf16_pow _ (high_bounds j).1 (high_bounds j).2.1
    cases neg <;> first | exact h | exact h.neg

theorem input_bf (b : Root) (p : OffsetSite) : BF16 (rootInput b p) := by
  rcases p with j | ⟨j, neg⟩
  · exact bf16_dyadic _ _ (digit_lt _ 8 _) (low_bounds j).2.2.1 (le_trans (low_bounds j).2.2.2 (by decide))
  · exact bf16_dyadic _ _ (mantissa_bounds b j neg).2 (le_trans (by decide) (high_bounds j).2.2.1)
      (high_bounds j).2.2.2

private theorem pow_bound {e : ℤ} (he : e ≤ 127) : |(2 : ℚ)^e| ≤ 2^127 := by
  rw [abs_of_pos (zpow_pos (by norm_num : 0 < (2 : ℚ)) e)]
  exact zpow_le_zpow_right₀ (by norm_num) he

theorem weight_bound (p : OffsetSite) : |weight p| ≤ 2^127 := by
  rcases p with j | ⟨j,neg⟩
  · exact pow_bound (low_bounds j).2.1
  · cases neg <;> simpa only [weight, Bool.false_eq_true, ↓reduceIte, abs_neg] using pow_bound (high_bounds j).2.1

def rootCode : OffsetSite → ℤ
  | .inl _ => 0
  | .inr _ => 127

theorem root_encoded (b : Root) (p : OffsetSite) : code 127 65504 (rootInput b p) = rootCode p := by
  rcases p with j | ⟨j,neg⟩
  · apply zero_high
    have hd := digit_lt (lo b) 8 j
    have hq : (digit (lo b) 8 j : ℚ) ≤ 256 := by exact_mod_cast hd.le
    have hpow := zpow_le_zpow_right₀ (by norm_num : (1 : ℚ) ≤ 2) (low_bounds j).2.2.2
    have hpos := zpow_pos (by norm_num : (0 : ℚ) < 2) (lowE j - lowS j)
    rw [rootInput, abs_of_nonneg (mul_nonneg (Nat.cast_nonneg _) hpos.le)]
    calc
      _ ≤ (digit (lo b) 8 j : ℚ) * (2 : ℚ) ^ (0 : ℤ) :=
        mul_le_mul_of_nonneg_left hpow (Nat.cast_nonneg _)
      _ ≤ _ := by rw [zpow_zero, mul_one]; linarith
  · apply saturated_high
    have hm : (128 : ℚ) ≤ mantissa b j neg := by exact_mod_cast (mantissa_bounds b j neg).1
    have he := zpow_le_zpow_right₀ (by norm_num : (1 : ℚ) ≤ 2) (high_bounds j).2.2.1
    calc
      _ = 128 * (2 : ℚ) ^ (16 : ℤ) := by norm_num
      _ ≤ _ := mul_le_mul hm he (by norm_num) (Nat.cast_nonneg _)

private theorem unshift (d : ℚ) (e s : ℤ) :
    (2 : ℚ)^s * (d * 2^(e-s)) = d * 2^e := by
  rw [mul_left_comm, ← zpow_add₀ (by norm_num : (2 : ℚ) ≠ 0), show s + (e-s) = e by omega]

private theorem low_product (b : Root) (j : Fin 50) :
    weight (.inl j) * rootInput b (.inl j) = placed (lo b) 8 j (-266) :=
  unshift _ _ _

private theorem high_product (b : Root) (j : Fin 17) :
    (∑ neg : Bool, weight (.inr (j,neg)) * rootInput b (.inr (j,neg))) = placed (hi b) 7 j 134 := by
  rw [Fintype.sum_bool]
  simp only [weight, rootInput, mantissa, Bool.false_eq_true, ↓reduceIte, Nat.cast_ofNat,
    Nat.cast_add, neg_mul, unshift, placed, highE]
  ring

theorem target (b : Root) :
    (∑ p : OffsetSite, weight p * rootInput b p) = (2 : ℚ)^(-266 : ℤ) * b.val := by
  have hlow : lo b < (2^8)^50 := Nat.mod_lt _ (by decide)
  have hhigh : hi b < (2^7)^17 := (Nat.div_lt_iff_lt_mul (by decide)).mpr b.isLt
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type]
  simp only [low_product, high_product, sum_placed _ _ _ _ hlow, sum_placed _ _ _ _ hhigh]
  have hb : (lo b : ℚ) + 2^400 * hi b = b.val := by exact_mod_cast Nat.mod_add_div b.val (2^400)
  rw [← hb]
  norm_num
  ring

theorem decoded_product (b : Root) :
    (∑ p : OffsetSite, decoded 7 65504 (weight p) * decoded 127 65504 (rootInput b p)) = 0 := by
  have he (p : OffsetSite) : decoded 127 65504 (rootInput b p) = 65504 * rootCode p := by
    rw [decoded, root_encoded]
  have hlow (j : Fin 50) : decoded 7 65504 (weight (.inl j)) * (65504 * rootCode (.inl j)) = 0 := by
    simp [rootCode]
  have hhigh (j : Fin 17) : (∑ neg : Bool, decoded 7 65504 (weight (.inr (j,neg))) *
      (65504 * rootCode (.inr (j,neg)))) = 0 := by
    rw [Fintype.sum_bool]
    simp [weight, rootCode, decoded, code_neg]
  simp only [he, Fintype.sum_sum_type, Fintype.sum_prod_type, hlow, hhigh, sum_const_zero, add_zero]

end CalibrationInformation.Necessary.OffsetFields
