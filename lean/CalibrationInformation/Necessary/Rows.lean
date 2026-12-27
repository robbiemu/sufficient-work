module

public import CalibrationInformation.Necessary.Words
import Mathlib.Tactic.NormNum

/-! The six active row types. Their local weight always rounds to zero. The
only decoded product comes from the column drive, since the anchor multiplies
zero. These values use the actual binary16 scale bits and ties-to-even codes. -/

@[expose] public section

namespace CalibrationInformation.Necessary

def divisor (on : Bool) : ℕ := if on then 7 else 8

def lowRow : Local → Bool
  | .L | .M => true
  | _ => false

def rowPeak (a : Local) : ℚ := if lowRow a then 21*u/2 else 7*v

def anchorWeight (a : Local) : ℚ := if a = .T then 0 else rowPeak a

def driveWeight (a : Local) : ℚ := if lowRow a then u else if a = .T then 7*v else v

def localWeight : Local → ℚ
  | .L => (2 : ℚ) ^ (-133 : ℤ)
  | .M => (2 : ℚ) ^ (-25 : ℤ)
  | .N => 4
  | .P => 1 / 8
  | .Q | .T => 2 ^ 13

def driveSite (a : Local) : Common := if lowRow a then .low else .high

def commonWeight (a : Local) (s : Common) : ℚ :=
  if s = .anchor then anchorWeight a else if s = driveSite a then driveWeight a else 0

def commonInput : Column → Common → ℚ
  | .inl _, .low => -u
  | .inr _, .high => 2 ^ 22
  | .inr _, .cap => 2 ^ 24
  | _, _ => 0

def wWord (on : Bool) (a : Local) := scaleWord (divisor on) (rowPeak a)
def wDecoded (on : Bool) (a : Local) (w : ℚ) := decoded 7 (halfValue (wWord on a)) w
def xDecoded (j : Column) (x : ℚ) := decoded 127 (halfValue (inputWord j)) x

def driveTarget (a : Local) (j : Column) : ℚ :=
  driveWeight a * commonInput j (driveSite a)

def driveDecoded (on : Bool) (a : Local) (j : Column) : ℚ :=
  wDecoded on a (driveWeight a) * xDecoded j (commonInput j (driveSite a))

/-- The two actual binary16 fields in every active row. -/
theorem wWord_bits (on : Bool) (a : Local) :
    wWord on a = if lowRow a then (if on then 2 else 1) else (if on then 30720 else 30464) := by
  cases a <;> cases on <;> decide +kernel

@[simp] theorem local_weight_decoded (on : Bool) (a : Local) : wDecoded on a (localWeight a) = 0 := by
  cases a <;> cases on <;> decide +kernel

@[simp] theorem w_decoded_zero (on : Bool) (a : Local) : wDecoded on a 0 = 0 := by
  simp [wDecoded, decoded, code_zero]

@[simp] theorem x_decoded_zero (j : Column) : xDecoded j 0 = 0 := by
  simp [xDecoded, decoded, code_zero]

def shift (a : Local) : ℚ :=
  if lowRow a then 1 / 2 ^ 48 else (if a = .T then 7 else 1) * η * 2 ^ 33

def driven (a : Local) : Column → Bool
  | .inl _ => lowRow a
  | .inr _ => !(lowRow a)

theorem drive_difference (a : Local) (j : Column) :
    driveDecoded true a j - driveDecoded false a j = if driven a j then shift a else 0 := by
  cases a <;> cases j <;> decide +kernel +revert

theorem undriven_input (second : Bool) (r : ℕ) (w : Word) (a : Local) (j : Column)
    (h : driven a j = false) : localInput second r w a j = 0 := by
  cases a <;> cases j <;> simp_all [driven, lowRow, localInput]

private theorem bf_u : BF16 u := by
  simpa [u] using bf16_pow (-24) (by decide) (by decide)

private theorem bf_v : BF16 v := by
  simpa [v] using bf16_pow 15 (by decide) (by decide)

private theorem bf_lowpeak : BF16 (21*u/2) := by
  convert bf16_dyadic 21 (-25) (by decide) (by decide) (by decide) using 1
  norm_num [u]

private theorem bf_highpeak : BF16 (7*v) := by
  simpa [v] using bf16_dyadic 7 15 (by decide) (by decide) (by decide)

theorem weight_common_bf16 (a : Local) (s : Common) : BF16 (commonWeight a s) := by
  cases a <;> cases s <;> first | exact bf16_zero | exact bf_lowpeak | exact bf_highpeak | exact bf_u | exact bf_v

theorem weight_local_bf16 (a : Local) : BF16 (localWeight a) := by
  cases a with
  | L => exact bf16_pow _ (by decide) (by decide)
  | M => exact bf16_pow _ (by decide) (by decide)
  | N => exact bf16_pow 2 (by decide) (by decide)
  | P => convert bf16_pow (-3) (by decide) (by decide) using 1
         norm_num [localWeight]
  | Q | T => exact bf16_pow 13 (by decide) (by decide)

theorem input_common_bf16 (j : Column) (s : Common) : BF16 (commonInput j s) := by
  cases j <;> cases s <;> first | exact bf16_zero | exact bf_u.neg |
    exact bf16_pow 22 (by decide) (by decide) | exact bf16_pow 24 (by decide) (by decide)

theorem common_bounded (a : Local) (s : Common) : |commonWeight a s| ≤ rowPeak a := by
  cases a <;> cases s <;> decide +kernel

theorem local_bounded (a : Local) : |localWeight a| ≤ rowPeak a := by
  cases a <;> decide +kernel

theorem rowPeak_pos (a : Local) : 0 < rowPeak a := by cases a <;> decide +kernel

theorem peak_attained (a : Local) :
    |commonWeight a (if a = .T then .high else .anchor)| = rowPeak a := by
  cases a <;> decide +kernel

end CalibrationInformation.Necessary
