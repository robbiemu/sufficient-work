module

public import CalibrationInformation.Normal.Bank.Blocks
public import CalibrationInformation.Normal.Bank.Domain

/-! The weight fields are public. All their represented nonzero values lie
between 2⁻¹² (inclusive) and 2 (exclusive). Each active row attains its stated
peak on coordinate zero, and the activation anchor carries zero weight. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset Necessary

def WeightOK (z : ℤ) : Prop :=
  Allowed z ∧ (z = 0 ∨ 1024 ≤ z.natAbs ∧ z.natAbs < 8388608)

instance (z : ℤ) : Decidable (WeightOK z) := by unfold WeightOK; infer_instance

theorem weight_format {z : ℤ} (h : WeightOK z) :
    BF16 (scalar z) ∧ (z = 0 ∨ 1/2^12 ≤ |scalar z| ∧ |scalar z| < 2) := by
  refine ⟨(allowed_bounded h.1).1, ?_⟩
  rcases h.2 with h | ⟨lo,hi⟩
  · exact Or.inl h
  · have lo' : (1024 : ℚ) ≤ z.natAbs := by exact_mod_cast lo
    have hi' : (z.natAbs : ℚ) < 8388608 := by exact_mod_cast hi
    rw [abs_scalar, scalar, Int.cast_natCast]
    exact Or.inr ⟨by linarith, by linarith⟩

set_option maxRecDepth 16000 in
private theorem common_facts : ∀ r b, let w := wCommon r (representative b)
    WeightOK w ∧ |w| ≤ wPeak r ∧ 8 ∣ w := by decide +kernel

private theorem private_facts : ∀ r f, let w := wPrivate r f
    WeightOK w ∧ |w| ≤ wPeak r ∧ 8 ∣ w := by decide +kernel

theorem wCommon_format (r : Row) (p : Common) : WeightOK (wCommon r p) := by
  rw [wCommon_block r p]
  exact (common_facts _ _).1

theorem wPrivate_format (r : Row) (f : Field) : WeightOK (wPrivate r f) := (private_facts _ _).1

theorem wCommon_bounded (r : Row) (p : Common) : |wCommon r p| ≤ wPeak r := by
  rw [wCommon_block r p]
  exact (common_facts _ _).2.1

theorem wPrivate_bounded (r : Row) (f : Field) : |wPrivate r f| ≤ wPeak r :=
  (private_facts _ _).2.1

theorem eight_dvd_wCommon (r : Row) (p : Common) : 8 ∣ wCommon r p := by
  rw [wCommon_block r p]
  exact (common_facts _ _).2.2

theorem eight_dvd_wPrivate (r : Row) (f : Field) : 8 ∣ wPrivate r f := (private_facts _ _).2.2

theorem wCommon_peak : ∀ r, |wCommon r 0| = wPeak r := by decide +kernel

theorem wCommon_anchor : ∀ r, wCommon r 1 = 0 := by decide +kernel

theorem wPeak_pos : ∀ r, 0 < wPeak r := by decide +kernel

def divisor (seven : Bool) : ℕ := if seven then 7 else 8

def wWord (seven : Bool) (r : Row) : HalfWord := scaleWord (divisor seven) (scalar (wPeak r))

theorem wHalfValue : ∀ seven r, halfValue (wWord seven r) = scalar (wScale seven r) := by
  decide +kernel

theorem scale_range : (∀ seven r, 1024 ≤ wScale seven r ∧ wScale seven r ≤ 4194304) ∧
    (∀ c, 1024 ≤ aScale c ∧ aScale c ≤ 4194304) := by decide +kernel

theorem wScale_pos (seven : Bool) (r : Row) : 0 < wScale seven r :=
  lt_of_lt_of_le (by decide) (scale_range.1 seven r).1

/-- W4 integer letters for the common and private parts of an active row. -/
def wCodeCommon (seven : Bool) (r : Row) (p : Common) : ℤ :=
  codeUnits 7 (wScale seven r) (wCommon r p)

def wCodePrivate (seven : Bool) (r : Row) (f : Field) : ℤ :=
  codeUnits 7 (wScale seven r) (wPrivate r f)

theorem wCodeCommon_block (seven : Bool) (r : Row) (p : Common) :
    wCodeCommon seven r p = wCodeCommon seven r (representative (blockOf p)) := by
  unfold wCodeCommon
  rw [wCommon_block r p]

set_option maxRecDepth 16000 in
set_option maxHeartbeats 4000000 in
/-- The sparse code-dot table in the data module is the dot of the actual
weighted public letters, including the two different bias signs. -/
private theorem code_blocks : ∀ seven t r c,
    (∑ b, (blockCount b : ℤ) *
      (wCodeCommon seven r (representative b) * aCode t c (commonAddr (representative b)))) =
      codeDot seven r c := by decide +kernel

theorem code_dot (seven t : Bool) (r : Row) (c : Col) :
    (∑ p, wCodeCommon seven r p * aCode t c (commonAddr p)) = codeDot seven r c := by
  rw [sum_common_blocks]
  · exact code_blocks seven t r c
  · intro p
    rw [wCodeCommon_block seven r p, aCode_block t c p]

theorem offset_decoded_zero : ∀ seven t c, q seven t 13 c = 0 := by decide +kernel

theorem q8_multiple_eight (t : Bool) (r : Row) (c : Col) : 8 ∣ q false t r c := by
  have h : ∀ j, 8 ∣ wScale false j := by decide +kernel
  exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (h r) _) _

end CalibrationInformation.Normal
