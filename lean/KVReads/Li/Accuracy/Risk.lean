module

public import KVReads.Li.Accuracy.Moments
import KVReads.SharedMarks.ChargedAccuracy
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Probability of violating (5)

Both tests are evaluated on the original shared tape. Neither is conditioned
on what the index proposed or the reader opened.
-/

@[expose] public section

open MeasureTheory

namespace KVReads.Li.Accuracy

open KVReads.SharedMarks.ChargedWords
open KVReads.SharedMarks.ChargedAccuracy
  (tapeLaw noiseSum_integrable measurableSet_htWeights)

noncomputable section

variable {ι : Type*} [Fintype ι] {w l : ι → ℝ} {τ : ℝ}

/-- Failure of either of the two inequalities for the exact HT estimator. -/
def failure (w : ι → ℝ) (v : ι → Output) (τ : ℝ) (l : ι → ℝ) : Set (ι → ℝ) :=
  {u | ¬ Good w v (estimate τ w l u)}

theorem failure_measurable (w : ι → ℝ) (v : ι → Output) (τ : ℝ) (l : ι → ℝ) :
    MeasurableSet (failure w v τ l) :=
  measurableSet_htWeights τ l (fun c => ¬ Good w v (fun i => w i + (c i - l i)))

/-- Apply Markov's inequality to the square on a specified violation event. -/
private theorem square_tail (s : Set (ι → ℝ)) (f : (ι → ℝ) → ℝ)
    (hint : Integrable (fun u => f u ^ 2) (tapeLaw ι))
    {c p : ℝ} (hc : 0 < c) (hs : ∀ u ∈ s, c ≤ |f u|)
    (hE : (∫ u, f u ^ 2 ∂tapeLaw ι) ≤ c ^ 2 * p) :
    (tapeLaw ι).real s ≤ p := by
  have hsub : s ⊆ {u | c ^ 2 ≤ f u ^ 2} := by
    intro u hu
    exact sq_le_sq.mpr ((abs_of_pos hc).le.trans (hs u hu))
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos hc)
  exact ((mul_le_mul_of_nonneg_left (measureReal_mono hsub) (sq_nonneg _)).trans
    (mul_meas_ge_le_integral_of_nonneg (ae_of_all _ fun _ => sq_nonneg _) hint _)).trans hE

variable [Nonempty ι]

/-- A denominator below three quarters of the original mass is at least
`D/4` away from it. -/
private theorem low_mass (hw : ∀ i, 0 < w i)
    (hE : (∫ u, ((∑ i, estimate τ w l u i) - (∑ i, w i))^2 ∂tapeLaw ι) ≤ τ * ∑ i, w i) :
    (tapeLaw ι).real {u | (∑ i, estimate τ w l u i) < 3 * (∑ i, w i) / 4} ≤
      16 * τ / ∑ i, w i := by
  let D := ∑ i, w i
  have hD : 0 < D := total_pos hw
  have hint : Integrable (fun u => ((∑ i, estimate τ w l u i) - (∑ i, w i))^2) (tapeLaw ι) := by
    simp_rw [massError_eq]
    simpa only [smul_eq_mul, mul_one, Real.norm_eq_abs, sq_abs] using
      noiseSum_integrable τ l (fun _ => (1 : ℝ))
  refine square_tail _ (fun u => (∑ i, estimate τ w l u i) - D) hint
    (c := D / 4) (by positivity) ?_ (hE.trans_eq ?_)
  · intro u hu
    change (∑ i, estimate τ w l u i) < 3 * D / 4 at hu
    exact le_trans (by linarith) (neg_le_abs _)
  · change τ * D = (D / 4)^2 * (16 * τ / D)
    field_simp
    ring

/-- A large centered numerator requires a separate tail bound. If the
original RMS is zero, the violation event is empty. -/
private theorem large_residual (hw : ∀ i, 0 < w i) (v : ι → Output) (hτ : 0 < τ)
    (hE : (∫ u, ‖residual w v (estimate τ w l u)‖^2 ∂tapeLaw ι) ≤
      τ * (∑ i, w i) * rms w v ^ 2) :
    (tapeLaw ι).real {u | (∑ i, w i) * rms w v / 80 < ‖residual w v (estimate τ w l u)‖} ≤
      80^2 * τ / ∑ i, w i := by
  let D := ∑ i, w i
  have hD : 0 < D := total_pos hw
  rcases (rms_nonneg w v).eq_or_lt with hM | hM
  · have hz := values_zero hw v hM.symm
    have he : {u | D * rms w v / 80 < ‖residual w v (estimate τ w l u)‖} = ∅ := by
      simp [hM.symm, residual, mean, hz]
    rw [he, measureReal_empty]
    exact div_nonneg (by positivity) hD.le
  have hint : Integrable (fun u => ‖residual w v (estimate τ w l u)‖^2) (tapeLaw ι) := by
    simp_rw [centered_eq hw]
    exact noiseSum_integrable _ _ _
  refine square_tail _ (fun u => ‖residual w v (estimate τ w l u)‖) hint
    (c := D * rms w v / 80) (by positivity) ?_ (hE.trans_eq ?_)
  · intro u hu
    rw [abs_of_nonneg (norm_nonneg _)]
    exact le_of_lt hu
  · change τ * D * rms w v ^ 2 = (D * rms w v / 80)^2 * (80^2 * τ / D)
    field_simp

/-- The two charges are `16 τ/D` and `80² τ/D`. Independence between the
violations is unnecessary. -/
theorem failure_bound (hw : ∀ i, 0 < w i) (v : ι → Output) (hτ : 0 < τ)
    (hl : ∀ i, 0 ≤ l i) (hlτ : ∀ i, l i ≤ τ) (hlw : ∀ i, l i ≤ w i) :
    tapeLaw ι (failure w v τ l) ≤ ENNReal.ofReal ((16 + 80^2) * τ / ∑ i, w i) := by
  let low := {u | (∑ i, estimate τ w l u i) < 3 * (∑ i, w i) / 4}
  let large := {u | (∑ i, w i) * rms w v / 80 < ‖residual w v (estimate τ w l u)‖}
  have cover : failure w v τ l ⊆ low ∪ large := by
    intro u hu
    by_cases h : u ∈ low
    · exact Or.inl h
    · exact Or.inr (lt_of_not_ge fun hb => hu ⟨le_of_not_gt h, hb⟩)
  obtain ⟨hd, hz⟩ := moments hw v hτ hl hlτ hlw
  have h := ((measureReal_mono cover).trans (measureReal_union_le _ _)).trans
    (add_le_add (low_mass hw hd) (large_residual hw v hτ hz))
  rw [add_mul, add_div]
  simpa only [measureReal_def, ENNReal.ofReal_toReal (measure_ne_top _ _)] using
    ENNReal.ofReal_le_ofReal h

end
end KVReads.Li.Accuracy
