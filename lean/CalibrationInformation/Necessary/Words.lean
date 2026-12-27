module

public import CalibrationInformation.Necessary.Biased
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.NormNum

/-! The five subwords are the little-endian decomposition of the two words
used in the counting proof. All variable inputs have fixed encoded A8 fields. -/

@[expose] public section

namespace CalibrationInformation.Necessary

set_option exponentiation.threshold 1200

namespace Word

def A (w : Word) := w.1.val % 2 ^ 108
def B (w : Word) := w.1.val / 2 ^ 108
def C (w : Word) := w.2.val % 2 ^ 144
def D (w : Word) := w.2.val / 2 ^ 144 % 2 ^ 112
def F (w : Word) := w.2.val / 2 ^ 256

theorem A_lt (w : Word) : A w < 2 ^ 108 := Nat.mod_lt _ (by decide)
theorem B_lt (w : Word) : B w < 2 ^ 108 := (Nat.div_lt_iff_lt_mul (by decide)).mpr w.1.isLt
theorem C_lt (w : Word) : C w < 2 ^ 144 := Nat.mod_lt _ (by decide)
theorem D_lt (w : Word) : D w < 2 ^ 112 := Nat.mod_lt _ (by decide)
theorem F_lt (w : Word) : F w < 2 ^ 16 := (Nat.div_lt_iff_lt_mul (by decide)).mpr w.2.isLt

theorem low_parts (w : Word) : A w + 2 ^ 108 * B w = w.1.val := Nat.mod_add_div _ _
theorem high_parts (w : Word) :
    C w + 2 ^ 144 * (D w + 2 ^ 112 * F w) = w.2.val := by
  unfold C D F
  rw [show (2 : ℕ) ^ 256 = 2 ^ 144 * 2 ^ 112 by decide, ← Nat.div_div_eq_div_mul,
    Nat.mod_add_div, Nat.mod_add_div]

end Word

/-- An integer of `r` controls the second-task permutation. The first task uses
the positive endpoint, for which the value of `r` is irrelevant. -/
def orderInput (second : Bool) (r : ℕ) : ℚ :=
  if second then -((128 + (r : ℚ)) * 2 ^ 120) else 128 * 2 ^ 120

def localInput (second : Bool) (r : ℕ) (w : Word) : Local → Column → ℚ
  | .L, .inl j => placed w.A 8 j (-133)
  | .M, .inl j => placed w.B 8 j (-133)
  | .N, .inr j => placed w.C 8 j (-133)
  | .P, .inr j => biased w.D 16 16 j
  | .Q, .inr j => biased w.F 112 3 j
  | .T, .inr j => if j = 0 then orderInput second r else 0
  | _, _ => 0

/-- Public codes in the local coordinates. The source words and the permutation
never appear here. -/
def localCode (second : Bool) : Local → Column → ℤ
  | .P, .inr j => if j.val < 16 then 127 else 0
  | .Q, .inr j => if j.val < 3 then 127 else 0
  | .T, .inr j => if j = 0 then (if second then -127 else 127) else 0
  | _, _ => 0

private theorem bf16_bytes (z j : ℕ) (hj : j < 18) : BF16 (placed z 8 j (-133)) := by
  apply bf16_dyadic _ _ (digit_lt z 8 j) <;> omega

private theorem bf16_order (second : Bool) (r : ℕ) (hr : r < 128) : BF16 (orderInput second r) := by
  cases second
  · simpa [orderInput] using bf16_dyadic 128 120 (by decide) (by decide) (by decide)
  · simpa [orderInput] using (bf16_dyadic (128+r) 120 (by omega) (by decide) (by decide)).neg

theorem localInput_bf16 (second : Bool) {r : ℕ} (hr : r < 128) (w : Word)
    (a : Local) (j : Column) : BF16 (localInput second r w a j) := by
  cases a <;> cases j with
  | inl j =>
    first | exact bf16_bytes _ _ (by omega) | exact bf16_zero
  | inr j =>
    first | exact bf16_zero | exact bf16_bytes _ _ j.isLt | exact bf16_D _ _ |
      exact bf16_F _ _ w.F_lt | (simp only [localInput]; split <;> first | exact bf16_order _ _ hr | exact bf16_zero)

private theorem bytes_le {z : ℕ} (hz : z < 2 ^ 108) (j : ℕ) :
    2 * |placed z 8 j (-133)| ≤ u := by
  rw [abs_of_nonneg (placed_nonneg ..)]
  have hn : (z : ℚ) ≤ 2 ^ 108 := by exact_mod_cast hz.le
  calc
    _ ≤ 2 * ((2 : ℚ)^(-133 : ℤ) * z) := mul_le_mul_of_nonneg_left (placed_le ..) (by norm_num)
    _ ≤ 2 * ((2 : ℚ)^(-133 : ℤ) * 2^108) := by gcongr
    _ = u := by norm_num [u]

theorem low_input_bound (second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Fin 14) :
    2 * |localInput second r w a (.inl j)| ≤ u := by
  cases a with
  | L => exact bytes_le w.A_lt _
  | M => exact bytes_le w.B_lt _
  | N | P | Q | T => norm_num [localInput,u]

private theorem code_C (w : Word) (j : ℕ) : code 127 65504 (placed w.C 8 j (-133)) = 0 := by
  apply zero_high
  rw [abs_of_nonneg (placed_nonneg ..)]
  have hc : (w.C : ℚ) ≤ 2 ^ 144 := by exact_mod_cast w.C_lt.le
  calc
    _ ≤ (2 : ℚ)^(-133 : ℤ) * w.C := placed_le ..
    _ ≤ (2 : ℚ)^(-133 : ℤ) * 2^144 := by gcongr
    _ = _ := by norm_num

private theorem code_order (second : Bool) (r : ℕ) :
    code 127 65504 (orderInput second r) = if second then -127 else 127 := by
  cases second <;> simp only [orderInput, Bool.false_eq_true, ↓reduceIte]
  · exact saturated_high (by norm_num)
  · apply code_neg_high
    have hr : 0 ≤ (r : ℚ) := Nat.cast_nonneg _
    norm_num
    linarith

theorem localInput_code (second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Column) :
    code 127 (halfValue (inputWord j)) (localInput second r w a j) = localCode second a j := by
  cases j with
  | inl j =>
    have hz := code_small 127 (by norm_num [u] : 0 < u) (low_input_bound second r w a j)
    cases a <;> simpa only [inputWord, half_min, localCode] using hz
  | inr j =>
    cases a with
    | L | M => simp [inputWord, localInput, localCode, code_zero]
    | N => simpa only [localInput, inputWord, half_cap, localCode] using code_C w j
    | P =>
      by_cases h : j.val < 16
      · simpa [localInput, localCode, inputWord, h] using
          saturated_high (biased_large w.D 16 16 j h (by decide) (by decide))
      · simp [localInput, localCode, biased, h, code_zero]
    | Q =>
      by_cases h : j.val < 3
      · simpa [localInput, localCode, inputWord, h] using
          saturated_high (biased_large w.F 112 3 j h (by decide) (by decide))
      · simp [localInput, localCode, biased, h, code_zero]
    | T => by_cases h : j = 0 <;> simp [localInput, localCode, inputWord, h, code_order, code_zero]

end CalibrationInformation.Necessary
