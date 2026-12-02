module

public import Mathlib.Analysis.InnerProductSpace.Projection.Basic
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The exact joint score envelope for a known head and a capped unread component. -/

@[expose] public section

open scoped InnerProductSpace
open Set

namespace GradientSelection

noncomputable def radialScore (a h β r : ℝ) : ℝ :=
  (a + β * r) / √(h ^ 2 + r ^ 2)

noncomputable def bestRadius (a h β R : ℝ) : ℝ :=
  if a ≤ 0 then R else min R (β * h ^ 2 / a)

noncomputable def envelope (a h β R : ℝ) : ℝ :=
  radialScore a h β (bestRadius a h β R)

private theorem radialScore_hasDerivAt {a h β : ℝ} (hh : 0 < h) (r : ℝ) :
    HasDerivAt (radialScore a h β)
      ((β * h ^ 2 - a * r) / (√(h ^ 2 + r ^ 2)) ^ 3) r := by
  have hs : 0 < h ^ 2 + r ^ 2 := by positivity
  have hsqrt := Real.sqrt_pos.2 hs
  have hnum : HasDerivAt (fun x : ℝ ↦ a + β * x) β r :=
    (hasDerivAt_const_mul β).const_add a
  have hradicand : HasDerivAt (fun x : ℝ ↦ h ^ 2 + x ^ 2) (2 * r) r := by
    simpa using ((hasDerivAt_id r).pow 2).const_add (h ^ 2)
  have hden := hradicand.sqrt hs.ne'
  unfold radialScore
  convert hnum.div hden hsqrt.ne' using 1
  have hsq := Real.sq_sqrt hs.le
  field_simp
  linear_combination -β * hsq

theorem bestRadius_mem {a h β R : ℝ} (hβ : 0 ≤ β) (hR : 0 ≤ R) :
    bestRadius a h β R ∈ Icc 0 R := by
  unfold bestRadius
  split_ifs with ha
  · exact ⟨hR, le_rfl⟩
  · exact ⟨le_min hR (div_nonneg (by positivity) (le_of_lt (lt_of_not_ge ha))), min_le_left ..⟩

/-- Scalar maximization after taking the largest feasible dot at each fixed radius. -/
theorem radialScore_le_envelope {a h β R r : ℝ}
    (hh : 0 < h) (hβ : 0 ≤ β) (hR : 0 ≤ R) (hr : r ∈ Icc 0 R) :
    radialScore a h β r ≤ envelope a h β R := by
  let s := bestRadius a h β R
  have hs : s ∈ Icc 0 R := bestRadius_mem (a := a) (h := h) hβ hR
  have hdiff : Differentiable ℝ (radialScore a h β) :=
    fun x ↦ (radialScore_hasDerivAt hh x).differentiableAt
  change radialScore a h β r ≤ radialScore a h β s
  by_cases hrs : r ≤ s
  · have hmono : MonotoneOn (radialScore a h β) (Icc 0 s) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc ..) hdiff.continuous.continuousOn
        hdiff.differentiableOn
      intro x hx
      obtain ⟨hx0, hxs⟩ := interior_subset hx
      rw [(radialScore_hasDerivAt hh x).deriv]
      apply div_nonneg _ (by positivity)
      by_cases ha : a ≤ 0
      · exact sub_nonneg.mpr ((mul_nonpos_of_nonpos_of_nonneg ha hx0).trans (by positivity))
      · have ha' : 0 < a := lt_of_not_ge ha
        have hbound : s ≤ β * h ^ 2 / a := by
          dsimp [s, bestRadius]
          rw [ite_eq_right ha]
          exact min_le_right ..
        have hxbound := (le_div_iff₀ ha').mp (hxs.trans hbound)
        linarith [mul_comm x a]
    exact hmono ⟨hr.1, hrs⟩ ⟨hs.1, le_rfl⟩ hrs
  · have hsR : s < R := (lt_of_not_ge hrs).trans_le hr.2
    have ha : ¬ a ≤ 0 := fun ha ↦ hsR.ne (by simp [s, bestRadius, ha])
    have ha' : 0 < a := lt_of_not_ge ha
    have hs_eq : s = β * h ^ 2 / a := by
      have hbound : β * h ^ 2 / a ≤ R := by
        by_contra! hgt
        exact hsR.ne (by simp [s, bestRadius, ha, min_eq_left hgt.le])
      simp [s, bestRadius, ha, min_eq_right hbound]
    have hanti : AntitoneOn (radialScore a h β) (Icc s R) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc ..) hdiff.continuous.continuousOn
        hdiff.differentiableOn
      intro x hx
      have hxs := (interior_subset hx : x ∈ Icc s R).1
      rw [(radialScore_hasDerivAt hh x).deriv]
      apply div_nonpos_of_nonpos_of_nonneg _ (by positivity)
      rw [hs_eq] at hxs
      have hxbound := (div_le_iff₀ ha').mp hxs
      linarith [mul_comm x a]
    exact hanti ⟨le_rfl, hs.2⟩ ⟨le_of_not_ge hrs, hr.2⟩ (le_of_not_ge hrs)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem radiusWithMaximalDot (v : E) {r : ℝ} (hr : 0 ≤ r)
    (hspace : r = 0 ∨ ∃ w : E, w ≠ 0) :
    ∃ z : E, ‖z‖ = r ∧ ⟪z, v⟫_ℝ = ‖v‖ * r := by
  by_cases hv : v = 0
  · rcases hspace with rfl | ⟨w, hw⟩
    · exact ⟨0, by simp⟩
    · refine ⟨(r / ‖w‖) • w, ?_, by simp [hv]⟩
      rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity),
        div_mul_cancel₀ _ (norm_ne_zero_iff.mpr hw)]
  · have hnorm : 0 < ‖v‖ := norm_pos_iff.mpr hv
    refine ⟨(r / ‖v‖) • v, ?_, ?_⟩
    · rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity),
        div_mul_cancel₀ _ hnorm.ne']
    · rw [real_inner_smul_left, real_inner_self_eq_norm_sq]
      field_simp

theorem projectedScore_eq (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) (horth : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0) (z : S) :
    ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖ =
      (⟪p, m⟫_ℝ + ⟪z, S.orthogonalProjectionOnto m⟫_ℝ) /
        √(‖p‖ ^ 2 + ‖z‖ ^ 2) := by
  have hnorm : ‖p + (z : E)‖ = √(‖p‖ ^ 2 + ‖z‖ ^ 2) := by
    rw [← Real.sqrt_sq (norm_nonneg (p + (z : E))), norm_add_sq_real, horth,
      mul_zero, add_zero]
    rfl
  rw [inner_add_left, hnorm, S.inner_orthogonalProjectionOnto_eq_of_mem_left]

/-- Actual unread vectors attain both endpoints of the sharp finite-cap envelope. -/
theorem sharpJointEnvelope (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) {R : ℝ} (hR : 0 ≤ R) (hp : p ≠ 0)
    (horth : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0)
    (hspace : R = 0 ∨ ∃ w : S, w ≠ 0) :
    let h := ‖p‖
    let a := ⟪p, m⟫_ℝ
    let β := ‖S.orthogonalProjectionOnto m‖
    let score (z : S) := ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖
    (∀ z : S, ‖z‖ ≤ R → -envelope (-a) h β R ≤ score z ∧ score z ≤ envelope a h β R)
      ∧ (∃ z : S, ‖z‖ ≤ R ∧ score z = envelope a h β R)
      ∧ (∃ z : S, ‖z‖ ≤ R ∧ score z = -envelope (-a) h β R) := by
  dsimp only
  let v := S.orthogonalProjectionOnto m
  let a := ⟪p, m⟫_ℝ
  let h := ‖p‖
  have hh : 0 < h := norm_pos_iff.mpr hp
  have hscore (z : S) :
      ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖ =
        (a + ⟪z, v⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) := by
    exact projectedScore_eq S p m horth z
  have hpointwise (b : ℝ) (w z : S) (hw : ‖w‖ = ‖v‖) (hz : ‖z‖ ≤ R) :
      (b + ⟪z, w⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) ≤ envelope b h ‖v‖ R := by
    have hsqrt : 0 < √(h ^ 2 + ‖z‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
    have hdot : ⟪z, w⟫_ℝ ≤ ‖v‖ * ‖z‖ := by
      simpa only [hw, mul_comm ‖z‖ ‖v‖] using real_inner_le_norm z w
    have hnum : b + ⟪z, w⟫_ℝ ≤ b + ‖v‖ * ‖z‖ := by linarith
    exact (div_le_div_of_nonneg_right hnum hsqrt.le).trans
      (radialScore_le_envelope hh (norm_nonneg v) hR ⟨norm_nonneg z, hz⟩)
  have hattained (b : ℝ) (w : S) (hw : ‖w‖ = ‖v‖) :
      ∃ z : S, ‖z‖ ≤ R ∧
        (b + ⟪z, w⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) = envelope b h ‖v‖ R := by
    let s := bestRadius b h ‖v‖ R
    have hs : s ∈ Icc 0 R := bestRadius_mem (norm_nonneg v) hR
    have hsr : s = 0 ∨ ∃ y : S, y ≠ 0 := by
      rcases hspace with hzero | hnonzero
      · exact Or.inl (le_antisymm (hs.2.trans_eq hzero) hs.1)
      · exact Or.inr hnonzero
    obtain ⟨z, hz, hdot⟩ := radiusWithMaximalDot w hs.1 hsr
    exact ⟨z, hz ▸ hs.2, by simp only [hdot, hw, hz, envelope, radialScore, s]⟩
  have hneg (z : S) :
      (-a + ⟪z, -v⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) =
        - (⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖) := by
    rw [hscore, inner_neg_right, ← neg_div]
    congr 1
    ring
  refine ⟨?_, ?_, ?_⟩
  · intro z hz
    refine ⟨?_, by rw [hscore]; exact hpointwise a v z rfl hz⟩
    have hlow := hpointwise (-a) (-v) z (norm_neg _) hz
    rw [hneg] at hlow
    exact neg_le.mp hlow
  · obtain ⟨z, hz, he⟩ := hattained a v rfl
    exact ⟨z, hz, (hscore z).trans he⟩
  · obtain ⟨z, hz, he⟩ := hattained (-a) (-v) (norm_neg _)
    rw [hneg] at he
    exact ⟨z, hz, neg_eq_iff_eq_neg.mp he⟩

end GradientSelection
