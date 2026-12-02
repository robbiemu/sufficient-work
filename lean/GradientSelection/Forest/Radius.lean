module

public import GradientSelection.Pairwise.Frames
public import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional

/-!
# Enlarging a row with two specified neighbors

Project onto the span of the neighbors. Its orthogonal complement contains a
unit vector whenever the ambient dimension is at least three, even if the two
neighbors coincide or vanish. Changing the length of the orthogonal component
therefore preserves both witnessed raw dots.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open scoped InnerProductSpace
open Submodule

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]

/-- Enlarge one norm, preserving its two raw dots, including all zero-row cases. -/
theorem enlarge_two_dots (hd : 3 ≤ Module.finrank ℝ V) (a b x : V)
    (r : ℝ) (hr : ‖x‖ ≤ r) :
    ∃ y : V, ‖y‖ = r ∧ ⟪a, y⟫_ℝ = ⟪a, x⟫_ℝ ∧ ⟪b, y⟫_ℝ = ⟪b, x⟫_ℝ := by
  classical
  let K := span ℝ ({a, b} : Set V)
  have hdim : Module.finrank ℝ K ≤ 2 :=
    (finrank_span_le_ncard _ (Set.toFinite _)).trans (by simpa using Set.ncard_insert_le a {b})
  have hproper : K ≠ ⊤ := fun h => by
    rw [h, finrank_top] at hdim
    omega
  obtain ⟨z, hz, hnz⟩ := exists_mem_ne_zero_of_ne_bot
    (show Kᗮ ≠ ⊥ from fun h => hproper (orthogonal_eq_bot_iff.mp h))
  let e := Pairwise.unitDirection z
  have he : ‖e‖ = 1 := Pairwise.norm_unitDirection hnz
  have heK : e ∈ Kᗮ := Kᗮ.smul_mem _ hz
  let p := K.starProjection x
  have hp : p ∈ K := K.starProjection_apply_mem _
  have hxp : x - p ∈ Kᗮ := K.sub_starProjection_mem_orthogonal _
  have hpr : ‖p‖ ≤ r := (K.norm_starProjection_apply_le x).trans hr
  let t := √(r ^ 2 - ‖p‖ ^ 2)
  have htsq : t ^ 2 = r ^ 2 - ‖p‖ ^ 2 :=
    Real.sq_sqrt (sub_nonneg.mpr (pow_le_pow_left₀ (norm_nonneg _) hpr 2))
  have ht : 0 ≤ t := Real.sqrt_nonneg _
  have hnorm : ‖p + t • e‖ ^ 2 = r ^ 2 := by
    rw [norm_add_sq_real, real_inner_smul_right, inner_right_of_mem_orthogonal hp heK,
      norm_smul, Real.norm_eq_abs, abs_of_nonneg ht, he]
    linarith
  have hdot (v : V) (hv : v ∈ K) : ⟪v, p + t • e⟫_ℝ = ⟪v, x⟫_ℝ := by
    have h := inner_right_of_mem_orthogonal hv hxp
    rw [inner_sub_right] at h
    rw [inner_add_right, real_inner_smul_right, inner_right_of_mem_orthogonal hv heK]
    linarith
  exact ⟨_, (sq_eq_sq₀ (norm_nonneg _) ((norm_nonneg _).trans hr)).mp hnorm,
    hdot a (subset_span (by simp)), hdot b (subset_span (by simp))⟩

/-- Reconstruct a child when its two anchors have already been placed. The
anchor lengths may have increased, and their common raw dot is fixed. -/
theorem attach_two_anchors (hd : 3 ≤ Module.finrank ℝ V)
    {a b A B : V} (ha : ‖a‖ ≤ ‖A‖) (hb : ‖b‖ ≤ ‖B‖)
    (hab : ⟪a, b⟫_ℝ = ⟪A, B⟫_ℝ) (x : V) (r : ℝ) (hr : ‖x‖ ≤ r) :
    ∃ y : V, ‖y‖ = r ∧ ⟪A, y⟫_ℝ = ⟪a, x⟫_ℝ ∧ ⟪B, y⟫_ℝ = ⟪b, x⟫_ℝ := by
  obtain ⟨a', ha', hba', hxa'⟩ := enlarge_two_dots hd b x a ‖A‖ ha
  obtain ⟨b', hb', hab', hxb'⟩ := enlarge_two_dots hd a' x b ‖B‖ hb
  obtain ⟨x', hx', hax', hbx'⟩ := enlarge_two_dots hd a' b' x r hr
  have hAB : ⟪a', b'⟫_ℝ = ⟪A, B⟫_ℝ := by
    rw [hab', real_inner_comm b a', hba', real_inner_comm a b, hab]
  obtain ⟨Q, hQA, hQB⟩ := Pairwise.exists_isometry_of_pair_gram ha' hb' hAB
  refine ⟨Q x', (Q.norm_map x').trans hx', ?_, ?_⟩
  · rw [← hQA, Q.inner_map_map, hax', real_inner_comm x a', hxa', real_inner_comm]
  · rw [← hQB, Q.inner_map_map, hbx', real_inner_comm x b', hxb', real_inner_comm]

end GradientSelection.Forest
