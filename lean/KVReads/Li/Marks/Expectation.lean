module

public import KVReads.Li.Marks.Majorant

/-!
# Integrating the receipt bound

There are m c proposals in expectation. For retries, the quadratic
factor for a full pass cancels the denominator in the ambiguity tail.
Only a fixed geometric moment remains.
-/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits

noncomputable section

variable {m H p : ℕ} {c : ℚ} {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

theorem geometric_nonneg (d : ℕ) : 0 ≤ geometricMoment d :=
  tsum_nonneg fun _ => by positivity

theorem base_pos (m H p : ℕ) : 1 ≤ (base m H p:ℝ) := by
  exact_mod_cast (show 1 ≤ base m H p by unfold base; omega)

theorem expected_retries (hv : Valid c p cut box) (d : ℕ) :
    ∫⁻ z, retries c p d box z ∂source m ≤
      ENNReal.ofReal ((base m H p:ℝ)^d * tailFactor m H * geometricMoment d) :=
  expected_polynomial_retry (source m) (bad c box) (bad_measurable c box)
    (tailFactor_nonneg m H) (base_pos m H p) (bad_mass hv) d

private theorem expected_initial (m H p d : ℕ) (hc : 0 < c) (hc1 : c ≤ 1) :
    (∫⁻ z, startRate m H p d * (1 + m * count c z) ∂source m) =
      ENNReal.ofReal (2048 * (H+1:ℝ) * (base m H p:ℝ)^d * (1 + (m:ℝ)^2*c)) := by
  have hm := count_measurable m hc hc1
  rw [lintegral_const_mul _ (f:=fun z : Seed m => 1 + (m:ℝ≥0∞) * count c z)
      (measurable_const.add (measurable_const.mul hm)),
    lintegral_add_left measurable_const, lintegral_const, measure_univ, one_mul,
    lintegral_const_mul _ hm, expected_count m hc hc1]
  have hc' : (0:ℝ) ≤ c := by exact_mod_cast hc.le
  simp (disch := positivity) only [startRate, ENNReal.ofReal_mul, ENNReal.ofReal_add, ENNReal.ofReal_pow,
    ENNReal.ofReal_natCast, ENNReal.ofReal_one, ENNReal.ofReal_ofNat]
  ring

private theorem expected_later (hv : Valid c p cut box) (d : ℕ) :
    (∫⁻ z, retryScale m H * retries c p d box z ∂source m) ≤
      ENNReal.ofReal (2048 * (H+1:ℝ) * (base m H p:ℝ)^d *
        (2 * (H+1:ℝ) * geometricMoment d)) := by
  rw [lintegral_const_mul _ (retries_measurable _ _ _ _)]
  apply (mul_le_mul_right (expected_retries hv d) _).trans
  have hs : retryScale m H = ENNReal.ofReal (2 * 2048 * (H+1:ℝ) * (m+1:ℝ)^2) := by
    simp (disch := positivity) only [retryScale, ENNReal.ofReal_mul, ENNReal.ofReal_add, ENNReal.ofReal_pow, ENNReal.ofReal_natCast,
      ENNReal.ofReal_one, ENNReal.ofReal_ofNat]
  rw [hs, ← ENNReal.ofReal_mul (by positivity)]
  apply le_of_eq
  congr 1
  unfold tailFactor
  field_simp

theorem expected_majorant (hv : Valid c p cut box) (d : ℕ) :
    (∫⁻ z, majorant c p d box z ∂source m) ≤ ENNReal.ofReal (limit m H p d c) := by
  have hm := count_measurable m hv.positive hv.unit
  unfold majorant
  rw [lintegral_add_left (f:=fun z : Seed m => startRate m H p d * (1 + m * count c z))
    (measurable_const.mul (measurable_const.add (measurable_const.mul hm))),
    expected_initial m H p d hv.positive hv.unit]
  apply (add_le_add le_rfl (expected_later hv d)).trans_eq
  have hc : (0:ℝ) ≤ c := by exact_mod_cast hv.positive.le
  have hg := geometric_nonneg d
  rw [← ENNReal.ofReal_add (by positivity) (by positivity), limit, ← mul_add]

end

end KVReads.Li.Marks
