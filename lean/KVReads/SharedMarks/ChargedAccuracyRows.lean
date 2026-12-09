module

public import KVReads.SharedMarks.IntervalLaw
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.MeasureTheory.Integral.Pi
public import Mathlib.Probability.Independence.Integration
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# Moments of the centered coefficients on the shared complete tape

A single real mark at each nonreference row serves every pair of head and level.
The diagonal term comes from splitting its unit interval. Distinct-coordinate
terms vanish by independence under the product measure.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal InnerProductSpace

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

/-- The complete pool tape shared by all planned head-level tests. -/
abbrev tapeLaw (ι : Type*) [Fintype ι] : Measure (ι → ℝ) :=
  Measure.pi fun _ => intervalLaw 0 1

instance unitIntervalProbability : IsProbabilityMeasure (intervalLaw 0 1) :=
  intervalLaw_isProbability zero_lt_one

/-- The HT weight of one pool row, with equality at the inclusion threshold. -/
def coeff (τ w u : ℝ) : ℝ := if u ≤ w / τ then τ else 0

/-- Difference between the estimated and true weight of one pool row. -/
def noise (τ w u : ℝ) : ℝ := coeff τ w u - w

theorem measurable_noise (τ w : ℝ) : Measurable (noise τ w) := by
  apply Measurable.sub _ measurable_const
  exact Measurable.ite measurableSet_Iic measurable_const measurable_const

theorem unitHit_probability {p : ℝ} (hp : 0 ≤ p) (hp₁ : p ≤ 1) :
    (intervalLaw 0 1).real (Iic p) = p := by
  rw [measureReal_def, intervalLaw, cond_apply measurableSet_Ioc, Ioc_inter_Iic]
  simp [Real.volume_Ioc, inf_eq_right.mpr hp₁, ENNReal.toReal_ofReal hp]

/-- Evaluate any statistic of this two-valued coefficient under the real mark law. -/
theorem integral_coeff {τ w : ℝ} (hτ : 0 < τ) (hw : 0 ≤ w) (hwτ : w ≤ τ)
    (f : ℝ → ℝ) :
    ∫ u, f (coeff τ w u) ∂intervalLaw 0 1 =
      w / τ * f τ + (1 - w / τ) * f 0 := by
  classical
  let s := Iic (w / τ)
  have hs : MeasurableSet s := measurableSet_Iic
  have heq : (fun u => f (coeff τ w u)) = s.piecewise (fun _ => f τ) (fun _ => f 0) := by
    funext u
    by_cases hu : u ≤ w / τ <;> simp [s, coeff, piecewise, hu]
  rw [heq, integral_piecewise hs (integrable_const _).integrableOn
    (integrable_const _).integrableOn]
  simp only [setIntegral_const, smul_eq_mul, measureReal_compl hs, probReal_univ, s,
    unitHit_probability (div_nonneg hw hτ.le) ((div_le_one hτ).2 hwτ)]

theorem rowMoments {τ w : ℝ} (hτ : 0 < τ) (hw : 0 ≤ w) (hwτ : w ≤ τ) :
    (∫ u, noise τ w u ∂intervalLaw 0 1) = 0 ∧
    (∫ u, noise τ w u ^ 2 ∂intervalLaw 0 1) = τ * w - w ^ 2 := by
  constructor
  · rw [show (fun u => noise τ w u) = (fun u => (fun x => x - w) (coeff τ w u)) from rfl,
      integral_coeff hτ hw hwτ (fun x => x - w)]
    field_simp
    ring
  · rw [show (fun u => noise τ w u ^ 2) =
      (fun u => (fun x => (x - w) ^ 2) (coeff τ w u)) from rfl, integral_coeff hτ hw hwτ (fun x => (x - w) ^ 2)]
    field_simp
    ring

variable {ι : Type*} [Fintype ι] {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

private theorem abs_noise_le (τ w u : ℝ) : ‖noise τ w u‖ ≤ |τ| + |w| := by
  unfold noise coeff
  split_ifs
  · exact abs_sub _ _
  · simp [abs_nonneg]

private theorem mixedIntegrable (τ : ℝ) (w : ι → ℝ) (i j : ι) :
    Integrable (fun u => noise τ (w i) (u i) * noise τ (w j) (u j)) (tapeLaw ι) := by
  have hm (k : ι) : Measurable (fun u : ι → ℝ => noise τ (w k) (u k)) :=
    (measurable_noise _ _).comp (measurable_pi_apply _)
  apply Integrable.of_bound ((hm i).mul (hm j)).aestronglyMeasurable
    ((|τ| + |w i|) * (|τ| + |w j|))
  exact ae_of_all _ fun u => (norm_mul _ _).le.trans
    (mul_le_mul (abs_noise_le _ _ _) (abs_noise_le _ _ _) (norm_nonneg _)
      (add_nonneg (abs_nonneg _) (abs_nonneg _)))

private theorem mixedIntegral {τ : ℝ} (w : ι → ℝ) (hτ : 0 < τ) (hw : ∀ i, 0 ≤ w i)
    (hwτ : ∀ i, w i ≤ τ) (i j : ι) [DecidableEq ι] :
    ∫ u, noise τ (w i) (u i) * noise τ (w j) (u j) ∂tapeLaw ι =
      if i = j then τ * w i - (w i) ^ 2 else 0 := by
  by_cases hij : i = j
  · subst j
    rw [ite_eq_left rfl]
    simp_rw [← sq]
    exact (integral_comp_eval (μ := fun _ : ι => intervalLaw 0 1) (i := i)
      (f := fun x => noise τ (w i) x ^ 2) ((measurable_noise _ _).pow_const 2).aestronglyMeasurable).trans
      (rowMoments hτ (hw i) (hwτ i)).2
  · have hi := (iIndepFun_pi (μ := fun _ : ι => intervalLaw 0 1)
        (X := fun k => noise τ (w k)) (fun k => (measurable_noise _ _).aemeasurable)).indepFun hij
    have hm (k : ι) : Measurable (fun u : ι → ℝ => noise τ (w k) (u k)) :=
      (measurable_noise _ _).comp (measurable_pi_apply _)
    rw [ite_eq_right hij, hi.integral_fun_mul_eq_mul_integral (hm i).aestronglyMeasurable
      (hm j).aestronglyMeasurable, integral_comp_eval (i := i) (measurable_noise _ _).aestronglyMeasurable,
      (rowMoments hτ (hw i) (hwτ i)).1, zero_mul]

/-- Expand the squared Hilbert norm before integrating, including all cross terms. -/
private theorem norm_sq_expansion (x : ι → ℝ) (v : ι → E) :
    ‖∑ i, x i • v i‖ ^ 2 = ∑ i, ∑ j, x i * x j * ⟪v i, v j⟫_ℝ := by
  simp only [← real_inner_self_eq_norm_sq, sum_inner, inner_sum, real_inner_smul_right,
    real_inner_smul_left, mul_assoc]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [real_inner_comm (v j) (v i)]

/-- Integrability of the square used by Markov follows on the full tape. -/
theorem noiseSum_integrable (τ : ℝ) (w : ι → ℝ) (v : ι → E) :
    Integrable (fun u => ‖∑ i, noise τ (w i) (u i) • v i‖ ^ 2) (tapeLaw ι) := by
  simp_rw [norm_sq_expansion]
  exact integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ =>
    (mixedIntegrable τ w i j).mul_const _

/-- Independent rows leave precisely the sum of their diagonal squared errors. -/
theorem noiseSum_secondMoment {τ : ℝ} (w : ι → ℝ) (v : ι → E)
    (hτ : 0 < τ) (hw : ∀ i, 0 ≤ w i) (hwτ : ∀ i, w i ≤ τ) :
    ∫ u, ‖∑ i, noise τ (w i) (u i) • v i‖ ^ 2 ∂tapeLaw ι =
      ∑ i, (τ * w i - (w i) ^ 2) * ‖v i‖ ^ 2 := by
  classical
  have hint (i j : ι) := (mixedIntegrable τ w i j).mul_const ⟪v i, v j⟫_ℝ
  simp_rw [norm_sq_expansion]
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hint i j]
  apply Finset.sum_congr rfl
  intro i _
  rw [integral_finsetSum _ fun j _ => hint i j]
  simp_rw [integral_mul_const, mixedIntegral w hτ hw hwτ]
  simp [ite_mul]

end
end KVReads.SharedMarks.ChargedAccuracy
