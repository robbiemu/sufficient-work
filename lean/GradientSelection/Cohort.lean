module

public import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
public import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Separate Gram panels and a common unknown orientation of the validation panel. -/

@[expose] public section

open scoped InnerProductSpace BigOperators

namespace GradientSelection

variable {E I V : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def SameGram {A : Type*} (x y : A → E) : Prop :=
  ∀ i j, ⟪x i, x j⟫_ℝ = ⟪y i, y j⟫_ℝ

noncomputable def weightedMean [Fintype V] (ω : V → ℝ) (b : V → E) : E :=
  ∑ i, ω i • b i

theorem SameGram.mean_norm_eq [Fintype V] {b c : V → E} (h : SameGram b c) (ω : V → ℝ) :
    ‖weightedMean ω b‖ = ‖weightedMean ω c‖ := by
  have hsq : ‖weightedMean ω b‖ ^ 2 = ‖weightedMean ω c‖ ^ 2 := by
    simp only [← real_inner_self_eq_norm_sq, weightedMean, sum_inner, inner_sum,
      real_inner_smul_left, real_inner_smul_right]
    simp_rw [show ∀ i j, ⟪b i, b j⟫_ℝ = ⟪c i, c j⟫_ℝ from h]
  exact sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _) |>.mp hsq

theorem SameGram.diff_norm_eq {b c : I → E} (h : SameGram b c) (i j : I) :
    ‖b i - b j‖ = ‖c i - c j‖ := by
  have hsq : ‖b i - b j‖ ^ 2 = ‖c i - c j‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_sub_sq_real]
    simp only [← real_inner_self_eq_norm_sq]
    rw [h i i, h i j, h j j]
  exact sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _) |>.mp hsq

theorem SameGram.isometry (b : I → E) (Q : E ≃ₗᵢ[ℝ] E) : SameGram (fun i ↦ Q (b i)) b :=
  fun i j ↦ Q.inner_map_map (b i) (b j)

theorem weightedMean_isometry [Fintype V] (ω : V → ℝ) (b : V → E) (Q : E ≃ₗᵢ[ℝ] E) :
    weightedMean ω (fun i ↦ Q (b i)) = Q (weightedMean ω b) := by
  simp [weightedMean, map_sum, map_smul]

private theorem support_direction (v b : E) :
    ∃ y : E, ‖y‖ = ‖b‖ ∧ ⟪v, y⟫_ℝ = ‖v‖ * ‖b‖ := by
  by_cases hv : v = 0
  · exact ⟨b, rfl, by simp [hv]⟩
  · have hnorm := norm_pos_iff.mpr hv
    refine ⟨(‖b‖ / ‖v‖) • v, ?_, ?_⟩
    · rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity),
        div_mul_cancel₀ _ hnorm.ne']
    · rw [real_inner_smul_right, real_inner_self_eq_norm_sq]
      field_simp

/-- Either rank-one extremal alignment is an actual isometry of the full latent space. -/
theorem rankOneOrientationEndpoints (v b : E) :
    (∃ Q : E ≃ₗᵢ[ℝ] E, ⟪v, Q b⟫_ℝ = ‖v‖ * ‖b‖) ∧
      (∃ Q : E ≃ₗᵢ[ℝ] E, ⟪v, Q b⟫_ℝ = -(‖v‖ * ‖b‖)) := by
  obtain ⟨y, hy, hdot⟩ := support_direction v b
  refine ⟨⟨(ℝ ∙ (b - y))ᗮ.reflection, ?_⟩, ⟨(ℝ ∙ (b - (-y)))ᗮ.reflection, ?_⟩⟩
  · rwa [Submodule.reflection_sub hy.symm]
  · have hnorm : ‖b‖ = ‖-y‖ := by rw [norm_neg, hy]
    rwa [Submodule.reflection_sub hnorm, inner_neg_right, neg_inj]

noncomputable def cohortPairGap (a γ : ℝ) (v b : E) : ℝ :=
  a + γ * ⟪v, b⟫_ℝ

/-- The observed cohorts may vary independently subject to their separate Grams.
Each endpoint is attained by leaving the candidates fixed and rotating the full validation panel. -/
theorem sharpCohortGap [Fintype V] (a γ : ℝ) (hγ : 0 ≤ γ)
    (x : I → E) (b : V → E) (ω : V → ℝ) (i j : I) :
    let radius := γ * ‖x i - x j‖ * ‖weightedMean ω b‖
    (∀ y : I → E, ∀ c : V → E, SameGram y x → SameGram c b →
      a - radius ≤ cohortPairGap a γ (y i - y j) (weightedMean ω c) ∧
        cohortPairGap a γ (y i - y j) (weightedMean ω c) ≤ a + radius)
    ∧ (∃ c : V → E, SameGram c b ∧
      cohortPairGap a γ (x i - x j) (weightedMean ω c) = a - radius)
    ∧ (∃ c : V → E, SameGram c b ∧
      cohortPairGap a γ (x i - x j) (weightedMean ω c) = a + radius) := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · intro y c hy hc
    have hb := abs_le.mp (abs_real_inner_le_norm (y i - y j) (weightedMean ω c))
    rw [hy.diff_norm_eq i j, hc.mean_norm_eq ω] at hb
    have hlo := mul_le_mul_of_nonneg_left hb.1 hγ
    have hhi := mul_le_mul_of_nonneg_left hb.2 hγ
    constructor <;> unfold cohortPairGap <;> linarith [mul_assoc γ ‖x i - x j‖ ‖weightedMean ω b‖]
  · obtain ⟨Q, hQ⟩ := (rankOneOrientationEndpoints (x i - x j) (weightedMean ω b)).2
    refine ⟨_, SameGram.isometry b Q, ?_⟩
    rw [cohortPairGap, weightedMean_isometry, hQ]
    ring
  · obtain ⟨Q, hQ⟩ := (rankOneOrientationEndpoints (x i - x j) (weightedMean ω b)).1
    refine ⟨_, SameGram.isometry b Q, ?_⟩
    rw [cohortPairGap, weightedMean_isometry, hQ]
    ring

/-- A selected set has a strict cutoff throughout the uncertainty class exactly when
all lower endpoints are positive. The vector x is the pre-normalized body panel. -/
theorem strictCohortCutoff_iff [Fintype V] (a : I → ℝ) (γ : ℝ) (hγ : 0 ≤ γ)
    (x : I → E) (b : V → E) (ω : V → ℝ) (selected : Set I) :
    (∀ y : I → E, ∀ c : V → E, SameGram y x → SameGram c b →
      ∀ i ∈ selected, ∀ j ∉ selected,
        0 < cohortPairGap (a i - a j) γ (y i - y j) (weightedMean ω c)) ↔
      ∀ i ∈ selected, ∀ j ∉ selected,
        0 < a i - a j - γ * ‖x i - x j‖ * ‖weightedMean ω b‖ := by
  constructor
  · intro h i hi j hj
    obtain ⟨c, hc, he⟩ := (sharpCohortGap (a i - a j) γ hγ x b ω i j).2.1
    rw [← he]
    exact h x c (fun _ _ ↦ rfl) hc i hi j hj
  · intro h y c hy hc i hi j hj
    exact (h i hi j hj).trans_le ((sharpCohortGap (a i - a j) γ hγ x b ω i j).1 y c hy hc).1

/-- If the selected row wins a tie, its lower endpoint may equal zero. -/
theorem cohortCutoffWithTies_iff [Fintype V] (a : I → ℝ) (γ : ℝ) (hγ : 0 ≤ γ)
    (x : I → E) (b : V → E) (ω : V → ℝ) (selected : Set I) (winsTie : I → I → Bool) :
    let accepts (i j : I) (gap : ℝ) := if winsTie i j then 0 ≤ gap else 0 < gap
    (∀ y : I → E, ∀ c : V → E, SameGram y x → SameGram c b →
      ∀ i ∈ selected, ∀ j ∉ selected,
        accepts i j (cohortPairGap (a i - a j) γ (y i - y j) (weightedMean ω c))) ↔
      ∀ i ∈ selected, ∀ j ∉ selected,
        accepts i j (a i - a j - γ * ‖x i - x j‖ * ‖weightedMean ω b‖) := by
  dsimp only
  constructor
  · intro h i hi j hj
    obtain ⟨c, hc, he⟩ := (sharpCohortGap (a i - a j) γ hγ x b ω i j).2.1
    rw [← he]
    exact h x c (fun _ _ ↦ rfl) hc i hi j hj
  · intro h y c hy hc i hi j hj
    have hlo := ((sharpCohortGap (a i - a j) γ hγ x b ω i j).1 y c hy hc).1
    have hh := h i hi j hj
    cases hTie : winsTie i j
    · simp only [hTie, Bool.false_eq_true, ↓reduceIte] at hh ⊢
      exact hh.trans_le hlo
    · simp only [hTie, ↓reduceIte] at hh ⊢
      exact hh.trans hlo

/-- The normalized body difference length is written using only the observed Gram. -/
theorem normalized_gram_diff_sq (x y : E) (d e : ℝ) :
    ‖d⁻¹ • x - e⁻¹ • y‖ ^ 2 =
      ⟪x, x⟫_ℝ / d ^ 2 + ⟪y, y⟫_ℝ / e ^ 2 - 2 * ⟪x, y⟫_ℝ / (d * e) := by
  rw [norm_sub_sq_real]
  simp only [← real_inner_self_eq_norm_sq, real_inner_smul_left, real_inner_smul_right,
    div_eq_mul_inv, mul_inv_rev]
  ring

theorem projection_eq_of_isometry_fixes (U : Submodule ℝ E) [U.HasOrthogonalProjection]
    (Q : E ≃ₗᵢ[ℝ] E) (hfix : ∀ u ∈ U, Q u = u) (z : E) :
    U.starProjection (Q z) = U.starProjection z := by
  have hd : Q z - z ∈ Uᗮ := by
    rw [U.mem_orthogonal]
    intro u hu
    have hinner : ⟪u, Q z⟫_ℝ = ⟪u, z⟫_ℝ := calc
      _ = ⟪Q u, Q z⟫_ℝ := by rw [hfix u hu]
      _ = _ := Q.inner_map_map u z
    rw [inner_sub_right, hinner, sub_self]
  apply sub_eq_zero.mp
  rw [← map_sub, Submodule.starProjection_apply, U.orthogonalProjectionOnto_apply_of_mem_orthogonal hd]
  rfl

/-- A fixed projection does not obstruct either orientation of the residual mean. -/
theorem residualAlignment (U : Submodule ℝ E) [U.HasOrthogonalProjection]
    (b : E) (y : Uᗮ) (hy : ‖y‖ = ‖Uᗮ.orthogonalProjectionOnto b‖) :
    ∃ Q : E ≃ₗᵢ[ℝ] E, (∀ u ∈ U, Q u = u) ∧ Q b = U.starProjection b + (y : E) := by
  let b' : E := U.starProjection b + (y : E)
  have hby : ⟪U.starProjection b, (y : E)⟫_ℝ = 0 :=
    Submodule.inner_right_of_mem_orthogonal (U.orthogonalProjectionOnto b).property y.property
  have hsq : ‖b‖ ^ 2 = ‖b'‖ ^ 2 := by
    rw [Submodule.norm_sq_eq_add_norm_sq_projection b U, show b' = _ from rfl,
      norm_add_sq_real, hby, mul_zero, add_zero]
    exact congrArg (fun t : ℝ ↦ ‖U.orthogonalProjectionOnto b‖ ^ 2 + t ^ 2) hy.symm
  have hnorm := (sq_eq_sq₀ (norm_nonneg b) (norm_nonneg b')).mp hsq
  have hdiff : b - b' ∈ Uᗮ := by
    have hreplace : b - b' = Uᗮ.starProjection b - (y : E) := by
      calc
        b - b' = U.starProjection b + Uᗮ.starProjection b - b' :=
          congrArg (fun x ↦ x - b') (U.starProjection_add_starProjection_orthogonal b).symm
        _ = _ := by dsimp [b']; abel
    rw [hreplace]
    exact Submodule.sub_mem _ (Uᗮ.orthogonalProjectionOnto b).property y.property
  refine ⟨(ℝ ∙ (b - b'))ᗮ.reflection, ?_, Submodule.reflection_sub hnorm⟩
  intro u hu
  exact Submodule.reflection_mem_subspace_eq_self
    (Submodule.mem_orthogonal_singleton_iff_inner_left.mpr
      (Submodule.inner_right_of_mem_orthogonal hu hdiff))

theorem subspacePairDot (U : Submodule ℝ E) [U.HasOrthogonalProjection] (v b : E) :
    ⟪v, b⟫_ℝ = ⟪v, U.starProjection b⟫_ℝ +
      ⟪Uᗮ.orthogonalProjectionOnto v, Uᗮ.orthogonalProjectionOnto b⟫_ℝ := by
  conv_lhs => rw [← U.starProjection_add_starProjection_orthogonal b]
  rw [inner_add_right, Submodule.inner_orthogonalProjectionOnto_eq_of_mem_right]
  rfl

/-- Sharp endpoint dot bounds conditional on a known projection of the validation mean. -/
theorem sharpProjectedCohortDot (U : Submodule ℝ E) [U.HasOrthogonalProjection] (v b : E) :
    let fixed := ⟪v, U.starProjection b⟫_ℝ
    let radius := ‖Uᗮ.orthogonalProjectionOnto v‖ * √(‖b‖ ^ 2 - ‖U.starProjection b‖ ^ 2)
    (∀ c : E, ‖c‖ = ‖b‖ → U.starProjection c = U.starProjection b →
      fixed - radius ≤ ⟪v, c⟫_ℝ ∧ ⟪v, c⟫_ℝ ≤ fixed + radius)
    ∧ (∃ Q : E ≃ₗᵢ[ℝ] E, (∀ u ∈ U, Q u = u) ∧ ⟪v, Q b⟫_ℝ = fixed - radius)
    ∧ (∃ Q : E ≃ₗᵢ[ℝ] E, (∀ u ∈ U, Q u = u) ∧ ⟪v, Q b⟫_ℝ = fixed + radius) := by
  have hlength (c : E) : ‖Uᗮ.orthogonalProjectionOnto c‖ =
      √(‖c‖ ^ 2 - ‖U.starProjection c‖ ^ 2) := by
    rw [Submodule.norm_sq_eq_add_norm_sq_projection c U]
    change _ = √(‖U.orthogonalProjectionOnto c‖ ^ 2 + _ - ‖U.orthogonalProjectionOnto c‖ ^ 2)
    rw [add_sub_cancel_left, Real.sqrt_sq (norm_nonneg _)]
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · intro c hc hproj
    have hb := abs_le.mp (abs_real_inner_le_norm (Uᗮ.orthogonalProjectionOnto v)
      (Uᗮ.orthogonalProjectionOnto c))
    rw [hlength c, hc, hproj] at hb
    rw [subspacePairDot U v c, hproj]
    constructor <;> linarith [hb.1, hb.2]
  · obtain ⟨y, hy, hdot⟩ := support_direction
      (Uᗮ.orthogonalProjectionOnto v) (Uᗮ.orthogonalProjectionOnto b)
    obtain ⟨Q, hfix, hQ⟩ := residualAlignment U b (-y) (by simpa using hy)
    refine ⟨Q, hfix, ?_⟩
    rw [hQ, inner_add_right, Submodule.coe_neg, inner_neg_right,
      ← Uᗮ.inner_orthogonalProjectionOnto_eq_of_mem_right, hdot, hlength b]
    ring
  · obtain ⟨y, hy, hdot⟩ := support_direction
      (Uᗮ.orthogonalProjectionOnto v) (Uᗮ.orthogonalProjectionOnto b)
    obtain ⟨Q, hfix, hQ⟩ := residualAlignment U b y hy
    refine ⟨Q, hfix, ?_⟩
    rw [hQ, inner_add_right, ← Uᗮ.inner_orthogonalProjectionOnto_eq_of_mem_right, hdot, hlength b]

end GradientSelection
