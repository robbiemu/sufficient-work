module

public import KVReads.Research.ScoreFeatures.FiniteDuality
public import KVReads.Moments.Decision

/-! Exact finite-histogram feature approximation for K1b3. A sign belongs to each
score bin. Its Boolean representation makes the whole cube finite. -/

@[expose] public section

namespace KFixedHistogram

open scoped BigOperators
open KVReads.Research.ScoreFeatures KVReads.Moments
noncomputable section

variable {I : Type} [Fintype I]

private def signValue (b : Bool) : ℝ := if b then 1 else -1

@[simp] private theorem abs_sign (b : Bool) : |signValue b| = 1 := by
  cases b <;> norm_num [signValue]

private def cube (n : I → ℕ) : (I → ℝ) →ₗ[ℝ] ((I → Bool) → ℝ) where
  toFun f σ := ∑ i, signValue (σ i) * ((n i : ℝ) * f i)
  map_add' f g := by ext σ; simp [mul_add, Finset.sum_add_distrib]
  map_smul' t f := by
    ext σ
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    exact Finset.sum_congr rfl fun _ _ ↦ by ring

private theorem cube_norm [DecidableEq I] (n : I → ℕ) (f : I → ℝ) :
    ‖cube n f‖ = ∑ i, (n i : ℝ) * |f i| := by
  classical
  have hterm (σ : I → Bool) (i : I) :
      |signValue (σ i) * ((n i : ℝ) * f i)| = (n i : ℝ) * |f i| := by
    simp [abs_mul]
  apply le_antisymm
  · apply (pi_norm_le_iff_of_nonneg (Finset.sum_nonneg fun i _ ↦ mul_nonneg (Nat.cast_nonneg (n i)) (abs_nonneg (f i)))).2
    intro σ
    change |∑ i, signValue (σ i) * ((n i : ℝ) * f i)| ≤ _
    simpa only [hterm] using Finset.abs_sum_le_sum_abs
      (fun i ↦ signValue (σ i) * ((n i : ℝ) * f i)) Finset.univ
  · let σ : I → Bool := fun i ↦ decide (0 ≤ f i)
    have each (i : I) : signValue (σ i) * ((n i : ℝ) * f i) = (n i : ℝ) * |f i| := by
      by_cases h : 0 ≤ f i
      · simp [σ, signValue, h, abs_of_nonneg h]
      · simp [σ, signValue, h, abs_of_neg (lt_of_not_ge h)]
    have hz : cube n f σ = ∑ i, (n i : ℝ) * |f i| := Finset.sum_congr rfl fun i _ ↦ each i
    rw [← hz]
    exact (le_abs_self _).trans (norm_le_pi_norm (cube n f) σ)

def residual (n : I → ℕ) (target fit : I → ℝ) : ℝ :=
  ∑ i, (n i : ℝ) * |target i - fit i|

/-- At a fixed histogram, the least count-weighted absolute residual equals
a signed numerator for one bin value u_i in [-1,1] per bin. Every feature in
the supplied subspace has exactly zero value-weighted sum. -/
theorem fixed_histogram_duality (n : I → ℕ) (space : Submodule ℝ (I → ℝ)) (target : I → ℝ) :
    ∃ (fit : I → ℝ) (u : I → ℝ), fit ∈ space ∧
      (∀ g ∈ space, residual n target fit ≤ residual n target g) ∧
      (∀ i, |u i| ≤ 1) ∧
      (∀ g ∈ space, ∑ i, u i * ((n i : ℝ) * g i) = 0) ∧
      ∑ i, u i * ((n i : ℝ) * target i) = residual n target fit := by
  classical
  let U := space.map (cube n)
  let v := cube n target
  have hdist (g : I → ℝ) : dist v (cube n g) = residual n target g := by
    rw [dist_eq_norm, ← map_sub, cube_norm]
    rfl
  have hclosed : IsClosed (U : Set ((I → Bool) → ℝ)) := U.isClosed_of_finiteDimensional
  obtain ⟨_, ⟨fit, hfit, rfl⟩, hmin⟩ := hclosed.exists_infDist_eq_dist ⟨0, U.zero_mem⟩ v
  obtain ⟨b, hb, hmass, hv⟩ := finite_dual_witness U v
  let u (i : I) := ∑ σ, b σ * signValue (σ i)
  have pull (g : I → ℝ) :
      ∑ i, u i * ((n i : ℝ) * g i) = ∑ σ, b σ * cube n g σ := by
    simp only [u, cube, LinearMap.coe_mk, AddHom.coe_mk, Finset.sum_mul, Finset.mul_sum, mul_assoc]
    rw [Finset.sum_comm]
  refine ⟨fit, u, hfit, ?_, ?_, ?_, ?_⟩
  · intro g hg
    rw [← hdist, ← hmin, ← hdist]
    exact Metric.infDist_le_dist_of_mem ⟨g, hg, rfl⟩
  · intro i
    exact (Finset.abs_sum_le_sum_abs _ _).trans (by simpa [abs_mul] using hmass)
  · intro g hg
    exact (pull g).trans (hb _ ⟨g, hg, rfl⟩)
  · have hq : ‖U.mkQ v‖ = Metric.infDist v (U : Set _) :=
      QuotientAddGroup.norm_mk (S := U.toAddSubgroup) v
    rw [pull, hv, hq, hmin, hdist]

end
end KFixedHistogram

#print axioms KFixedHistogram.fixed_histogram_duality
