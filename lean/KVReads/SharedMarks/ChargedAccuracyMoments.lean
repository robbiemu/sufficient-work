module

public import KVReads.SharedMarks.ChargedAccuracyTotals
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The two centered square bounds on each preplanned complete-tape experiment. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

variable {ι E : Type*} [Fintype ι] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

private theorem noiseSum_secondMoment_le {τ : ℝ} (w : ι → ℝ) (v : ι → E)
    (hτ : 0 < τ) (hw : ∀ i, 0 ≤ w i) (hwτ : ∀ i, w i ≤ τ) :
    ∫ u, ‖∑ i, noise τ (w i) (u i) • v i‖ ^ 2 ∂tapeLaw ι ≤
      τ * ∑ i, w i * ‖v i‖ ^ 2 := by
  rw [noiseSum_secondMoment w v hτ hw hwτ, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (sub_le_self _ (sq_nonneg _)) (sq_nonneg _)

theorem residual_sq_integrable {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ref : E) (v : ι → E)
    (τ : ℝ) :
    Integrable (fun u => ‖residual τ w ref v u‖ ^ 2) (tapeLaw ι) := by
  simp_rw [residual_eq_noiseSum hw]
  exact noiseSum_integrable _ _ _

theorem massError_sq_integrable (τ : ℝ) (w : ι → ℝ) :
    Integrable (fun u => (mass (htWeights τ w u) - mass w) ^ 2) (tapeLaw ι) := by
  simp_rw [massError_eq_noiseSum]
  simpa only [smul_eq_mul, mul_one, Real.norm_eq_abs, sq_abs] using
    noiseSum_integrable τ w (fun _ => (1 : ℝ))

/-- Centering the numerator at the dense mean controls a vector error under the original
product law. The denominator has a separate square bound under exactly the same law. -/
theorem centeredMoments {τ : ℝ} (w : ι → ℝ) (ref : E) (v : ι → E)
    (hτ : 0 < τ) (hw : ∀ i, 0 ≤ w i) (hwτ : ∀ i, w i ≤ τ) :
    (∫ u, ‖residual τ w ref v u‖ ^ 2 ∂tapeLaw ι) ≤ τ * mass w * rms w ref v ^ 2 ∧
    (∫ u, (mass (htWeights τ w u) - mass w) ^ 2 ∂tapeLaw ι) ≤ τ * mass w := by
  constructor
  · simp_rw [residual_eq_noiseSum hw]
    refine (noiseSum_secondMoment_le w _ hτ hw hwτ).trans ?_
    rw [mul_assoc, mass_mul_rms_sq hw]
    apply mul_le_mul_of_nonneg_left _ hτ.le
    have h := centeredEnergy hw ref v
    linarith [sq_nonneg ‖ref - mean w ref v‖, mul_nonneg (mass_pos hw).le (sq_nonneg ‖mean w ref v‖)]
  · simp_rw [massError_eq_noiseSum]
    have h := noiseSum_secondMoment_le w (fun _ => (1 : ℝ)) hτ hw hwτ
    simp only [smul_eq_mul, mul_one, Real.norm_eq_abs, sq_abs, abs_one, one_pow] at h
    exact h.trans (mul_le_mul_of_nonneg_left (le_add_of_nonneg_left zero_le_one) hτ.le)

end
end KVReads.SharedMarks.ChargedAccuracy
