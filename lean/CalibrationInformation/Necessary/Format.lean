module

public import Mathlib.Data.Int.Log
public import Mathlib.Data.Rat.Floor
public import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Exact finite BF16 operands, positive binary16 scale words and W4/A8 codes.
The rank of a nonnegative finite binary16 word is its unsigned bit pattern.
Adjacent binades share their endpoint, so rounding up across a binade is a
carry into the exponent field. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

/-- Finite BF16 fields. The reserved all-ones exponent is excluded. -/
structure BFloat where
  negative : Bool
  exponent : Fin 255
  fraction : Fin 128

def BFloat.units (w : BFloat) : ℕ :=
  if w.exponent = 0 then w.fraction.val
  else (128 + w.fraction.val) * 2 ^ (w.exponent.val - 1)

def BFloat.value (w : BFloat) : ℚ :=
  (if w.negative then -1 else 1) * w.units / 2 ^ 133

def BF16 (x : ℚ) : Prop := ∃ w : BFloat, w.value = x

private theorem normalized_units (shift d : ℕ) (hs : shift ≤ 253) (hd : d < 256) :
    ∃ e : Fin 255, ∃ f : Fin 128, (BFloat.mk false e f).units = d * 2 ^ shift := by
  induction shift generalizing d with
  | zero =>
    by_cases h : d < 128
    · exact ⟨0, ⟨d, h⟩, by simp [BFloat.units]⟩
    · exact ⟨1, ⟨d - 128, by omega⟩, by simp [BFloat.units]; omega⟩
  | succ n ih =>
    by_cases h : 128 ≤ d
    · refine ⟨⟨n + 2, by omega⟩, ⟨d - 128, by omega⟩, ?_⟩
      have hn : (⟨n + 2, by omega⟩ : Fin 255) ≠ 0 := by simp [Fin.ext_iff]
      simp [BFloat.units, hn, Nat.add_sub_of_le h]
    · obtain ⟨e, f, hef⟩ := ih (2 * d) (by omega) (by omega)
      refine ⟨e, f, hef.trans ?_⟩
      rw [pow_succ]
      ring

/-- At most eight significand bits with a representable least-bit exponent. -/
theorem bf16_dyadic (d : ℕ) (e : ℤ) (hd : d < 256) (he : -133 ≤ e) (he' : e ≤ 120) :
    BF16 ((d : ℚ) * (2 : ℚ) ^ e) := by
  let n := (e + 133).toNat
  have hn : (n : ℤ) = e + 133 := Int.toNat_of_nonneg (by omega)
  obtain ⟨a, f, h⟩ := normalized_units n d (by omega) hd
  refine ⟨⟨false, a, f⟩, ?_⟩
  simp only [BFloat.value, Bool.false_eq_true, ↓reduceIte, one_mul, h, Nat.cast_mul, Nat.cast_pow,
    Nat.cast_ofNat]
  rw [← zpow_natCast (2 : ℚ) n, hn, zpow_add₀ (by norm_num : (2 : ℚ) ≠ 0)]
  ring

theorem bf16_zero : BF16 0 := by simpa using bf16_dyadic 0 0 (by decide) (by decide) (by decide)

theorem bf16_pow (e : ℤ) (lo : -133 ≤ e) (hi : e ≤ 127) : BF16 ((2 : ℚ) ^ e) := by
  by_cases h : e ≤ 120
  · simpa using bf16_dyadic 1 e (by decide) lo h
  · have h' := bf16_dyadic 128 (e-7) (by decide) (by omega) (by omega)
    have heq : (2 : ℚ) ^ e = 128 * (2 : ℚ) ^ (e - 7) := by
      calc
        _ = (2 : ℚ) ^ (7 + (e - 7)) := by rw [show (7 : ℤ) + (e - 7) = e by omega]
        _ = _ := by rw [zpow_add₀ (by norm_num : (2 : ℚ) ≠ 0)]; norm_num
    simpa only [heq, Nat.cast_ofNat] using h'

theorem BF16.neg {x : ℚ} (h : BF16 x) : BF16 (-x) := by
  obtain ⟨⟨b, e, f⟩, rfl⟩ := h
  refine ⟨⟨!b, e, f⟩, ?_⟩
  cases b <;> by_cases he : e = 0 <;> simp [BFloat.value, BFloat.units, he, neg_div]

/-- Round the magnitude to the nearest integer, sending either midpoint to even. -/
def roundMag (x : ℚ) : ℕ :=
  let n := ⌊x⌋₊
  if 2 * (x - n) < 1 then n
  else if 1 < 2 * (x - n) then n + 1
  else if n % 2 = 0 then n else n + 1

/-- All finite nonnegative binary16 fields, ordered by their bit patterns. -/
abbrev HalfWord := Fin (31 * 1024)

def halfValue (w : HalfWord) : ℚ :=
  let e := w.val / 1024
  let f := w.val % 1024
  if e = 0 then f / 2 ^ 24
  else (1024 + (f : ℚ)) * (2 : ℚ) ^ ((e : ℤ) - 25)

/-- Clamp the minimum scale to the least subnormal. A zero vector uses one.
For a normal input, its binade determines the binary16 unit in the last place. -/
def scaleWord (divisor : ℕ) (peak : ℚ) : HalfWord :=
  if peak = 0 then 15360 else
  let x := peak / divisor
  if 65504 ≤ x then 31743 else
  let e := max (-14) (Int.log 2 x)
  let step := (2 : ℚ) ^ (e - 10)
  let w := (e + 14).toNat * 1024 + roundMag (x / step)
  ⟨min 31743 (max 1 w), Nat.lt_of_le_of_lt (min_le_left _ _) (by decide)⟩

/-- Symmetric saturation to the signed grid of magnitude at most `limit`. -/
def code (limit : ℕ) (s x : ℚ) : ℤ :=
  (if x < 0 then -1 else 1) * (min limit (roundMag (|x| / s)) : ℕ)

def decoded (limit : ℕ) (s x : ℚ) : ℚ := s * code limit s x

theorem code_zero (limit : ℕ) (s : ℚ) : code limit s 0 = 0 := by
  simp [code, roundMag]

private theorem roundMag_zero {x : ℚ} (_hn : 0 ≤ x) (hx : 2*x ≤ 1) : roundMag x = 0 := by
  have hf : ⌊x⌋₊ = 0 := Nat.floor_eq_zero.mpr (by linarith)
  simp only [roundMag, hf, Nat.cast_zero, sub_zero, ite_eq_right hx.not_gt, Nat.zero_mod, ↓reduceIte,
    ite_self]

theorem code_small (limit : ℕ) {s x : ℚ} (hs : 0 < s) (hx : 2 * |x| ≤ s) :
    code limit s x = 0 := by
  have h : 2 * (|x| / s) ≤ 1 := by
    rw [← mul_div_assoc, div_le_one hs]
    exact hx
  simp [code, roundMag_zero (div_nonneg (abs_nonneg _) hs.le) h]

theorem code_saturated (limit : ℕ) {s x : ℚ} (hs : 0 < s) (hx : (limit : ℚ) * s ≤ |x|) :
    code limit s x = (if x < 0 then -1 else 1) * (limit : ℤ) := by
  have hfloor : limit ≤ ⌊|x|/s⌋₊ :=
    (Nat.le_floor_iff (div_nonneg (abs_nonneg _) hs.le)).mpr ((le_div_iff₀ hs).mpr hx)
  have hround : ∀ y : ℚ, ⌊y⌋₊ ≤ roundMag y := by
    intro y
    dsimp [roundMag]
    split_ifs <;> omega
  simp [code, min_eq_left (hfloor.trans (hround _))]

theorem scale_at_cap {d : ℕ} {p : ℚ} (hp : p ≠ 0) (h : 65504 ≤ p / d) :
    scaleWord d p = 31743 := by simp [scaleWord, hp, h]

def peak {ι : Type*} [Fintype ι] [Nonempty ι] (v : ι → ℚ) : ℚ :=
  univ.sup' univ_nonempty fun i ↦ |v i|

theorem abs_le_peak {ι : Type*} [Fintype ι] [Nonempty ι] (v : ι → ℚ) (i : ι) :
    |v i| ≤ peak v := le_sup' (f := fun j ↦ |v j|) (mem_univ i)

theorem peak_eq {ι : Type*} [Fintype ι] [Nonempty ι] (v : ι → ℚ) (p : ℚ)
    (upper : ∀ i, |v i| ≤ p) (i : ι) (attains : |v i| = p) : peak v = p :=
  le_antisymm (sup'_le _ _ (fun j _ ↦ upper j)) (attains ▸ abs_le_peak v i)

end CalibrationInformation.Necessary
