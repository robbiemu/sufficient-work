module

public import KVReads.Moments.Decision
public import Mathlib.MeasureTheory.Measure.ProbabilityMeasure
public import Mathlib.MeasureTheory.Integral.Lebesgue.Add

/-! Randomized decoders share an output law whenever the observations agree. -/

@[expose] public section

namespace KVReads.Moments

open MeasureTheory
open scoped ENNReal

variable {r : ℕ} {a b : ℝ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [MeasurableSpace E]

/-- Extended nonnegative expected loss includes output laws with infinite first moment. -/
noncomputable def expectedLoss (R : Observation r a b E → ProbabilityMeasure E)
    (H : History a b E) : ℝ≥0∞ :=
  ∫⁻ z, ENNReal.ofReal (‖z - H.output‖ / H.scale) ∂(R (H.observe r) : Measure E)

/-- With the same output law on both histories, the expected loss exceeds a strict
tolerance on at least one of them. -/
theorem lt_expectedLoss_or_opposite [BorelSpace E] {t : ℝ}
    (R : Observation r a b E → ProbabilityMeasure E) (ht : 0 ≤ t) (H : History a b E)
    (hobs : H.opposite.observe r = H.observe r) (hM : 0 < H.scale)
    (hgap : t < ‖H.output‖ / H.scale) :
    ENNReal.ofReal t < expectedLoss R H ∨ ENNReal.ofReal t < expectedLoss R H.opposite := by
  let μ := (R (H.observe r) : Measure E)
  let loss (y x : E) := ENNReal.ofReal (‖x - y‖ / H.scale)
  let radius := ‖H.output‖ / H.scale
  have hp (x : E) : ENNReal.ofReal (radius + radius) ≤ loss H.output x + loss (-H.output) x := by
    have h := ENNReal.ofReal_le_ofReal <| two_point_radius_le x H.output hM.le
    simpa only [loss, radius, ENNReal.ofReal_add (div_nonneg (norm_nonneg _) hM.le)
      (div_nonneg (norm_nonneg _) hM.le)] using h
  have hsum : ENNReal.ofReal (radius + radius) ≤ expectedLoss R H + expectedLoss R H.opposite := by
    calc
      _ = ∫⁻ _ : E, ENNReal.ofReal (radius + radius) ∂μ := by simp [μ]
      _ ≤ ∫⁻ x, loss H.output x + loss (-H.output) x ∂μ := lintegral_mono hp
      _ = (∫⁻ x, loss H.output x ∂μ) + ∫⁻ x, loss (-H.output) x ∂μ :=
        lintegral_add_left (by dsimp [loss]; fun_prop) _
      _ = _ := by simp only [expectedLoss, hobs, History.opposite_output, History.opposite_scale, loss, μ]
  by_contra! low
  have hlt : ENNReal.ofReal (t + t) < ENNReal.ofReal (radius + radius) :=
    (ENNReal.ofReal_lt_ofReal_iff_of_nonneg (add_nonneg ht ht)).2 (add_lt_add hgap hgap)
  rw [ENNReal.ofReal_add ht ht] at hlt
  exact (not_le_of_gt hlt) (hsum.trans (add_le_add low.1 low.2))

theorem expected_lower_bound_of_pair [BorelSpace E] {t : ℝ}
    (R : Observation r a b E → ProbabilityMeasure E) (ht : 0 ≤ t) (H : History a b E)
    (hobs : H.opposite.observe r = H.observe r) (hM : 0 < H.scale)
    (hgap : t < ‖H.output‖ / H.scale) :
    ∃ G : History a b E, 0 < G.scale ∧ ENNReal.ofReal t < expectedLoss R G := by
  rcases lt_expectedLoss_or_opposite R ht H hobs hM hgap with h | h
  · exact ⟨H, hM, h⟩
  · exact ⟨H.opposite, H.opposite_scale.symm ▸ hM, h⟩

end KVReads.Moments
