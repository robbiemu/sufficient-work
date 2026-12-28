module

public import CalibrationInformation.Payload.Native
public import CalibrationInformation.Normal.Bank.Format

/-! Regression cases for the last partial tile, signs, midpoint rounding,
saturation, and the magnitude restriction on the normal-scale bank. -/

@[expose] public section

namespace CalibrationInformation.Boundary

open Necessary Payload.Native Finset

set_option maxRecDepth 16000

theorem short_groups : groups 65 = 2 := by decide +kernel

theorem owner_change : (owner (m := 65) (63, 31)).val = 0 ∧ (owner (m := 65) (64, 31)).val = 1 := by
  decide +kernel

theorem last_tile : (univ.filter fun e : Entry 65 ↦ (owner e).val = 1).card = 32 := by
  decide +kernel

theorem signed_zero : ∀ b : Bool, (BFloat.mk b 0 0).value = 0 := by decide +kernel

theorem low_midpoints : halfValue (scaleWord 7 0) = 1 ∧ halfValue (scaleWord 7 (21/2^25)) = 2/2^24 ∧
    halfValue (scaleWord 8 (21/2^25)) = 1/2^24 := by decide +kernel

theorem signed_parity : code 7 (2/2^24) (1/2^24) = 0 ∧ code 7 (2/2^24) (-1/2^24) = 0 ∧
    code 7 (2/2^24) (-3/2^24) = -2 := by decide +kernel

theorem saturation : (scaleWord 7 (2^19)).val = 31743 ∧ (scaleWord 8 (2^19)).val = 31743 := by
  decide +kernel

/-- The A8 code in the first column cannot certify the envelope. -/
theorem subnormal :
    BF16 ((2:ℚ)^(-133:ℤ)) ∧ ¬Normal.BoundedBF ((2:ℚ)^(-133:ℤ)) ∧
      code 127 (halfValue 0x0f7f) ((2:ℚ)^(-133:ℤ)) = code 127 (halfValue 0x0f7f) 0 := by
  refine ⟨bf16_pow (-133) le_rfl (by decide), ?_, by decide +kernel⟩
  intro h
  exact (by decide +kernel : ¬((2:ℚ)^(-133:ℤ) = 0 ∨
    1/2^14 ≤ |(2:ℚ)^(-133:ℤ)| ∧ |(2:ℚ)^(-133:ℤ)| < 16)) h.2

end CalibrationInformation.Boundary
