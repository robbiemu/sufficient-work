module

public import CalibrationInformation.Necessary.Digits
public import CalibrationInformation.Necessary.Count
public import Mathlib.Data.Fintype.Sum
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/-! Typed addresses of the sparse bank. The unused coordinates pad its inner
dimension to the requested width. Each group has 53 active rows and eleven
spare slots. One spare slot in group zero carries the offset. -/

@[expose] public section

namespace CalibrationInformation.Necessary

inductive Common | anchor | low | high | cap
  deriving DecidableEq

instance : Inhabited Common := ⟨.anchor⟩

instance : Fintype Common :=
  ⟨{.anchor, .low, .high, .cap}, fun i ↦ by cases i <;> decide⟩

inductive Local | L | M | N | P | Q | T
  deriving DecidableEq

instance : Fintype Local :=
  ⟨{.L, .M, .N, .P, .Q, .T}, fun i ↦ by cases i <;> decide⟩

abbrev Column := Fin 14 ⊕ Fin 18
abbrev OffsetSite := Fin 50 ⊕ Fin 17 × Bool
abbrev Site (g padding : ℕ) := Common ⊕ (Fin g × Local) ⊕ OffsetSite ⊕ Fin padding
abbrev ActiveRow := Fin 5 ⊕ Fin 48
abbrev Row := ActiveRow ⊕ Fin 11

def activeKind : ActiveRow → Local
  | .inl i => ![Local.L, .M, .N, .P, .Q] i
  | .inr _ => .T

def u : ℚ := 1 / 2 ^ 24
def v : ℚ := 2 ^ 15

def inputWord : Column → HalfWord
  | .inl _ => 1
  | .inr _ => 31743

@[simp] theorem half_min : halfValue 1 = u := by decide +kernel
@[simp] theorem half_cap : halfValue 31743 = 65504 := by decide +kernel
@[simp] theorem low_peak : scaleWord 127 u = 1 := by decide +kernel

theorem high_peak {p : ℚ} (h : 2 ^ 24 ≤ p) : scaleWord 127 p = 31743 := by
  apply scale_at_cap (by linarith)
  norm_num
  linarith

theorem zero_high {x : ℚ} (h : |x| ≤ 2 ^ 11) : code 127 65504 x = 0 :=
  code_small _ (by norm_num) (by linarith)

theorem saturated_high {x : ℚ} (h : 2 ^ 23 ≤ x) : code 127 65504 x = 127 := by
  have hn : 0 ≤ x := by linarith
  rw [code_saturated _ (by norm_num) (by rw [abs_of_nonneg hn]; norm_num; linarith)]
  simp [hn.not_gt]

theorem code_neg (limit : ℕ) (s x : ℚ) : code limit s (-x) = -code limit s x := by
  rcases lt_trichotomy x 0 with h | h | h
  · simp [code, h, h.le]
  · simp [h, code_zero]
  · simp [code, h, h.not_gt]

theorem code_neg_high {x : ℚ} (h : 2 ^ 23 ≤ x) : code 127 65504 (-x) = -127 := by
  rw [code_neg, saturated_high h]

theorem column_count : Fintype.card Column = 32 := by decide +kernel
theorem row_count : Fintype.card Row = 64 := by decide +kernel
theorem site_count (g padding : ℕ) : Fintype.card (Site g padding) = 6*g + 88 + padding := by
  have hc : Fintype.card Common = 4 := by decide
  have hl : Fintype.card Local = 6 := by decide
  simp only [Site, OffsetSite, Fintype.card_sum, Fintype.card_prod, Fintype.card_fin, hc, hl,
    Fintype.card_bool]
  omega

end CalibrationInformation.Necessary
