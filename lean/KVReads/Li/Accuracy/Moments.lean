module

public import KVReads.Li.Accuracy.Energy
public import KVReads.SharedMarks.ChargedAccuracyRows

/-!
# The shared tape and the two second moments

Give a row its true weight in the noise calculation only if it is in the
pool and light. At a zero noise weight the coefficient is deterministic on
the support (0,1]. The product law is always indexed by the original IDs.
-/

@[expose] public section

open MeasureTheory

namespace KVReads.Li.Accuracy

open KVReads.SharedMarks.ChargedWords
open KVReads.SharedMarks.ChargedAccuracy
  (tapeLaw noise coeff measurable_noise rowMoments noiseSum_secondMoment)

noncomputable section

variable {ι : Type*} {w l : ι → ℝ} {τ : ℝ}

/-- Only these rows contribute a Bernoulli fluctuation. -/
def light [DecidableEq ι] (R : Finset ι) (τ : ℝ) (w : ι → ℝ) (i : ι) : ℝ :=
  if i ∉ R ∧ w i < τ then w i else 0

theorem light_bounds [DecidableEq ι] (R : Finset ι) (hw : ∀ i, 0 < w i) (hτ : 0 < τ) (i : ι) :
    0 ≤ light R τ w i ∧ light R τ w i ≤ τ ∧ light R τ w i ≤ w i := by
  unfold light
  split
  · next h => exact ⟨(hw i).le, h.2.le, le_rfl⟩
  · exact ⟨le_rfl, hτ.le, (hw i).le⟩

/-- Analysis only. The reader uses the reported IDs, never this full tape. -/
def estimate (τ : ℝ) (w l u : ι → ℝ) (i : ι) : ℝ := w i + noise τ (l i) (u i)

/-- This pointwise correspondence includes window rows, sure hits, and ties. -/
theorem coefficients_eq_estimate [DecidableEq ι] {R hit : Finset ι} (hτ : 0 < τ)
    {u : ι → ℝ} (hu : ∀ i, u i ∈ Set.Ioc (0 : ℝ) 1)
    (hh : ∀ i, i ∈ hit ↔ i ∉ R ∧ u i ≤ w i / τ) :
    coefficients R hit τ w = estimate τ w (light R τ w) u := by
  funext i
  have hz : ¬ u i ≤ 0 := not_le.mpr (hu i).1
  by_cases hr : i ∈ R
  · simp [coefficients, hh, hr, estimate, light, noise, coeff, hz]
  by_cases ht : w i < τ
  · by_cases hi : u i ≤ w i / τ <;>
      simp [coefficients, hh, hr, estimate, light, ht, noise, coeff, hi, max_eq_right ht.le]
  · have hwτ := le_of_not_gt ht
    have hi := (hu i).2.trans ((one_le_div hτ).mpr hwτ)
    simp [coefficients, hh, hr, estimate, light, ht, noise, coeff, hi, hz, max_eq_left hwτ]

variable [Fintype ι]

/-- The denominator is unbiased. The theorem makes no such assertion for the ratio. -/
theorem expected_mass (w : ι → ℝ) (hτ : 0 < τ) (hl : ∀ i, 0 ≤ l i) (hlτ : ∀ i, l i ≤ τ) :
    ∫ u, ∑ i, estimate τ w l u i ∂tapeLaw ι = ∑ i, w i := by
  have hint (i : ι) : Integrable (fun u => noise τ (l i) (u i)) (tapeLaw ι) := by
    apply integrable_comp_eval (i := i)
    apply Integrable.of_bound (measurable_noise _ _).aestronglyMeasurable (|τ| + |l i|)
    apply ae_of_all
    intro t
    unfold noise coeff
    split
    · exact abs_sub _ _
    · simp
  have he (i : ι) : Integrable (fun u => estimate τ w l u i) (tapeLaw ι) :=
    (integrable_const (w i)).add (hint i)
  rw [integral_finsetSum _ fun i _ => he i]
  apply Finset.sum_congr rfl
  intro i _
  unfold estimate
  rw [integral_add (integrable_const _) (hint i), integral_comp_eval (i := i)
    (measurable_noise _ _).aestronglyMeasurable, (rowMoments hτ (hl i) (hlτ i)).1]
  simp

private theorem noise_energy {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (hw : ∀ i, l i ≤ w i) (hτ : 0 < τ) (hl : ∀ i, 0 ≤ l i) (hlτ : ∀ i, l i ≤ τ)
    (v : ι → E) :
    ∫ u, ‖∑ i, noise τ (l i) (u i) • v i‖^2 ∂tapeLaw ι ≤ τ * ∑ i, w i * ‖v i‖^2 := by
  rw [noiseSum_secondMoment l v hτ hl hlτ, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right
    ((sub_le_self _ (sq_nonneg _)).trans (mul_le_mul_of_nonneg_left (hw i) hτ.le)) (sq_nonneg _)

theorem massError_eq (τ : ℝ) (w l u : ι → ℝ) :
    (∑ i, estimate τ w l u i) - (∑ i, w i) = ∑ i, noise τ (l i) (u i) := by
  simp [estimate, Finset.sum_add_distrib]

variable [Nonempty ι]

theorem centered_eq (hw : ∀ i, 0 < w i) (v : ι → Output) (τ : ℝ) (l u : ι → ℝ) :
    residual w v (estimate τ w l u) = ∑ i, noise τ (l i) (u i) • (v i - mean w v) := by
  simp [residual_eq hw, estimate]

/-- The two square bounds hold on the same product measure. The second uses
the original energy rather than an empirical estimate from the sample. -/
theorem moments (hw : ∀ i, 0 < w i) (v : ι → Output) (hτ : 0 < τ)
    (hl : ∀ i, 0 ≤ l i) (hlτ : ∀ i, l i ≤ τ) (hlw : ∀ i, l i ≤ w i) :
    (∫ u, ((∑ i, estimate τ w l u i) - (∑ i, w i))^2 ∂tapeLaw ι) ≤ τ * ∑ i, w i ∧
    (∫ u, ‖residual w v (estimate τ w l u)‖^2 ∂tapeLaw ι) ≤
      τ * (∑ i, w i) * rms w v ^ 2 := by
  constructor
  · simp_rw [massError_eq]
    simpa only [smul_eq_mul, mul_one, Real.norm_eq_abs, sq_abs, abs_one, one_pow] using
      noise_energy hlw hτ hl hlτ (fun _ => (1 : ℝ))
  · simp_rw [centered_eq hw]
    refine (noise_energy hlw hτ hl hlτ _).trans ?_
    rw [centeredEnergy hw, mul_assoc]
    exact mul_le_mul_of_nonneg_left
      (sub_le_self _ (mul_nonneg (total_pos hw).le (sq_nonneg _))) hτ.le

end
end KVReads.Li.Accuracy
