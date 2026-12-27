module

public import CalibrationInformation.Normal.Bank.Data
import Mathlib.Algebra.Order.Floor.Semifield
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Integer units agree with the BF16 operand fields and with the rational
nearest-even encoder. In particular the envelope includes all finite BF16
inputs permitted by the manuscript. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Necessary

@[simp] theorem scalar_zero : scalar 0 = 0 := by simp [scalar]

@[simp] theorem scalar_neg (z : ℤ) : scalar (-z) = -scalar z := by simp [scalar, neg_div]

theorem abs_scalar (z : ℤ) : |scalar z| = scalar z.natAbs := by
  simp only [scalar, abs_div, abs_of_nonneg (by positivity : (0 : ℚ) ≤ 2^22),
    ← Int.cast_abs, ← Int.natCast_natAbs, Int.cast_natCast]

theorem scalar_injective : Function.Injective scalar := by
  intro x y h
  simpa [scalar] using h

theorem scalar_le {x y : ℤ} : scalar x ≤ scalar y ↔ x ≤ y := by
  rw [scalar, scalar, div_le_div_iff_of_pos_right (by norm_num)]
  exact_mod_cast Iff.rfl

theorem scalar_mul (x y : ℤ) : scalar x * scalar y = productValue (x*y) := by
  simp [scalar, productValue]
  ring

theorem product_square (x y : ℤ) :
    (productValue x - productValue y)^2 = lossValue ((x-y)^2) := by
  simp [productValue, lossValue]
  ring

theorem round_ratio (n d : ℕ) (hd : 0 < d) :
    roundMag ((n : ℚ) / d) = nearest n d := by
  have dp : (0 : ℚ) < d := by exact_mod_cast hd
  have qr : ((n % d : ℕ) : ℚ) + d * (n / d : ℕ) = n := by exact_mod_cast Nat.mod_add_div n d
  have h : (n : ℚ) / d - (n / d : ℕ) = (n % d : ℕ) / d := by
    field_simp
    linarith
  have h₁ : ((2 * ((n % d : ℕ) : ℚ)) / d < 1) ↔ 2*(n%d) < d := by
    rw [div_lt_one dp]; norm_cast
  have h₂ : (1 < (2 * ((n % d : ℕ) : ℚ)) / d) ↔ d < 2*(n%d) := by
    rw [one_lt_div dp]; norm_cast
  simp only [roundMag, Nat.floor_div_eq_div, h, ← mul_div_assoc, h₁, h₂, nearest]

theorem rational_code (cap : ℕ) {s : ℤ} (hs : 0 < s) (x : ℤ) :
    code cap (scalar s) (scalar x) = codeUnits cap s x := by
  have h₁ : (scalar x < 0) ↔ x < 0 := by
    rw [scalar, div_lt_iff₀ (by norm_num), zero_mul]
    exact_mod_cast Iff.rfl
  have h₂ : |scalar x| / scalar s = (x.natAbs : ℚ) / s.toNat := by
    rw [abs_scalar]
    simp only [scalar, Int.cast_natCast, div_div_div_cancel_right₀ (by norm_num : (2:ℚ)^22 ≠ 0)]
    have : (s.toNat : ℚ) = s := by exact_mod_cast Int.toNat_of_nonneg hs.le
    rw [this]
  simp only [Necessary.code, codeUnits, h₁, h₂, round_ratio _ _ (by omega : 0 < s.toNat)]

/-- The BF16 fields and format envelope specified directly on the represented rational. -/
def BoundedBF (y : ℚ) : Prop := BF16 y ∧ (y = 0 ∨ 1/2^14 ≤ |y| ∧ |y| < 16)

private def word (e : Fin 18) (f : Fin 128) : BFloat :=
  ⟨false, ⟨113+e.val, by omega⟩, f⟩

private theorem word_value (e : Fin 18) (f : Fin 128) :
    (word e f).value = scalar (magnitude e f) := by
  have hn : ((⟨113+e.val, by omega⟩ : Fin 255) ≠ 0) := by
    intro h
    have h' := congrArg Fin.val h
    change 113 + e.val = 0 at h'
    omega
  have hs : 113 + e.val - 1 = (e.val + 1) + 111 := by omega
  simp [word, BFloat.value, BFloat.units, hn, hs, pow_add, magnitude, scalar]
  ring

theorem magnitude_bounds (e : Fin 18) (f : Fin 128) :
    256 ≤ magnitude e f ∧ magnitude e f < 2^26 := by
  have lo := Nat.mul_le_mul (show 128 ≤ 128 + f.val by omega)
    (Nat.pow_le_pow_right (by decide : 0 < 2) (show 1 ≤ e.val + 1 by omega))
  have hi := Nat.mul_le_mul (show 128 + f.val ≤ 255 by omega)
    (Nat.pow_le_pow_right (by decide : 0 < 2) (show e.val+1 ≤ 18 by omega))
  unfold magnitude
  omega

private theorem abs_word_value (w : BFloat) : |w.value| = (w.units : ℚ) / 2^133 := by
  rcases w with ⟨b,e,f⟩
  cases b <;> simp [BFloat.value, abs_div]

private theorem unsigned_magnitude {z : ℤ} (e : Fin 18) (f : Fin 128)
    (hz : z.natAbs = magnitude e f) : BoundedBF (scalar z) := by
  have hf : BF16 (scalar (z.natAbs : ℤ)) := ⟨word e f, by rw [word_value, hz]⟩
  have habs : |scalar z| = (magnitude e f : ℚ) / 2^22 := by
    rw [abs_scalar, hz, scalar, Int.cast_natCast]
  obtain ⟨lo,hi⟩ := magnitude_bounds e f
  refine ⟨?_, Or.inr ⟨?_, ?_⟩⟩
  · rcases Int.natAbs_eq z with h | h
    · rwa [← h] at hf
    · simpa only [← scalar_neg, ← h] using hf.neg
  · rw [habs]
    have : (256 : ℚ) ≤ magnitude e f := by exact_mod_cast lo
    linarith
  · rw [habs]
    have : (magnitude e f : ℚ) < 2^26 := by exact_mod_cast hi
    linarith

theorem allowed_bounded {z : ℤ} (h : Allowed z) : BoundedBF (scalar z) := by
  rcases h with rfl | ⟨e,f,h⟩
  · exact ⟨scalar_zero ▸ bf16_zero, Or.inl scalar_zero⟩
  · exact unsigned_magnitude e f h

private theorem exponent_range (w : BFloat) (lo : 1/2^14 ≤ |w.value|) (hi : |w.value| < 16) :
    113 ≤ w.exponent.val ∧ w.exponent.val < 131 := by
  rw [abs_word_value] at lo hi
  have hu : 2^119 ≤ w.units ∧ w.units < 2^137 := by
    constructor
    · exact_mod_cast (show (2:ℚ)^119 ≤ w.units by linarith)
    · exact_mod_cast (show (w.units:ℚ) < 2^137 by linarith)
  by_cases he : w.exponent = 0
  · simp only [BFloat.units, he, ↓reduceIte] at hu
    omega
  · simp only [BFloat.units, he, ↓reduceIte] at hu
    constructor
    · by_contra! h
      have := Nat.mul_le_mul (show 128 + w.fraction.val ≤ 255 by omega)
        (Nat.pow_le_pow_right (by decide : 0 < 2) (show w.exponent.val-1 ≤ 111 by omega))
      omega
    · by_contra! h
      have := Nat.mul_le_mul (show 128 ≤ 128 + w.fraction.val by omega)
        (Nat.pow_le_pow_right (by decide : 0 < 2) (show 130 ≤ w.exponent.val-1 by omega))
      omega

/-- Every permitted BF16 source has an integer representative on this grid. -/
theorem bounded_iff (y : ℚ) : BoundedBF y ↔ ∃ z, Allowed z ∧ scalar z = y := by
  constructor
  · rintro ⟨⟨w,rfl⟩, hz | ⟨lo,hi⟩⟩
    · exact ⟨0, Or.inl rfl, by rw [hz, scalar_zero]⟩
    · obtain ⟨el,eh⟩ := exponent_range w lo hi
      let e : Fin 18 := ⟨w.exponent.val - 113, by omega⟩
      have he : (word e w.fraction).exponent = w.exponent := by
        apply Fin.ext
        change 113 + (w.exponent.val - 113) = w.exponent.val
        omega
      rcases w with ⟨b,k,f⟩
      have hv := word_value e f
      change (BFloat.mk false _ f).value = _ at hv
      change ((⟨_, _⟩ : Fin 255) = k) at he
      rw [he] at hv
      cases b
      · exact ⟨magnitude e f, Or.inr ⟨e,f,rfl⟩, hv.symm⟩
      · refine ⟨-(magnitude e f : ℤ), Or.inr ⟨e,f, by simp⟩, ?_⟩
        rw [scalar_neg, ← hv]
        by_cases hk : k = 0 <;> simp [BFloat.value, BFloat.units, hk, neg_div]
  · rintro ⟨z,h,rfl⟩
    exact allowed_bounded h

end CalibrationInformation.Normal
