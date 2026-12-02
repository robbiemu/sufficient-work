module

public import Mathlib.Analysis.InnerProductSpace.Projection.Basic
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The exact set of squared norms after observing one directional numerator. -/

@[expose] public section

open scoped InnerProductSpace

namespace GradientSelection

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem directional_residual_iff (v z : E) (r : ℝ) (hv : v ≠ 0) :
    ⟪z, v⟫_ℝ = r ↔
      ∃ w : E, ⟪w, v⟫_ℝ = 0 ∧ z = (r / ‖v‖ ^ 2) • v + w := by
  have hnorm : 0 < ‖v‖ ^ 2 := pow_pos (norm_pos_iff.mpr hv) 2
  have hdot : ⟪(r / ‖v‖ ^ 2) • v, v⟫_ℝ = r := by
    rw [real_inner_smul_left, real_inner_self_eq_norm_sq, div_mul_cancel₀ _ hnorm.ne']
  constructor
  · intro hz
    refine ⟨z - (r / ‖v‖ ^ 2) • v, ?_, ?_⟩
    · rw [inner_sub_left, hz, hdot, sub_self]
    · abel
  · rintro ⟨w, hw, rfl⟩
    rw [inner_add_left, hdot, hw, add_zero]

theorem directional_residual_norm_sq (v w : E) (r : ℝ)
    (hv : v ≠ 0) (hw : ⟪w, v⟫_ℝ = 0) :
    ‖(r / ‖v‖ ^ 2) • v + w‖ ^ 2 = r ^ 2 / ‖v‖ ^ 2 + ‖w‖ ^ 2 := by
  rw [norm_add_sq_real, real_inner_smul_left, ← real_inner_comm v w, hw, mul_zero, mul_zero,
    add_zero, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs]
  have hnorm : ‖v‖ ≠ 0 := norm_ne_zero_iff.mpr hv
  field_simp

private theorem orthogonal_sqNorm_realized {v w : E} (hw : w ≠ 0)
    (horth : ⟪w, v⟫_ℝ = 0) {s : ℝ} (hs : 0 ≤ s) :
    ∃ u : E, ⟪u, v⟫_ℝ = 0 ∧ ‖u‖ ^ 2 = s := by
  refine ⟨(√s / ‖w‖) • w, ?_, ?_⟩
  · rw [real_inner_smul_left, horth, mul_zero]
  · rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity),
      div_mul_cancel₀ _ (norm_ne_zero_iff.mpr hw), Real.sq_sqrt hs]

/-- Orthogonal decomposition of the observed and unread pieces gives the sharp norm range.
The submodule direction is the projected validation vector. -/
theorem directional_norm_range (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) (r u : ℝ) (hp : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0)
    (hv : S.orthogonalProjectionOnto m ≠ 0) :
    (∃ z : S, ⟪(z : E), m⟫_ℝ = r ∧ ‖p + z‖ ^ 2 = u) ↔
      ∃ w : S, ⟪w, S.orthogonalProjectionOnto m⟫_ℝ = 0 ∧
        u = ‖p‖ ^ 2 + r ^ 2 / ‖S.orthogonalProjectionOnto m‖ ^ 2 + ‖w‖ ^ 2 := by
  let v := S.orthogonalProjectionOnto m
  have hdot (z : S) : ⟪z, v⟫_ℝ = ⟪(z : E), m⟫_ℝ :=
    S.inner_orthogonalProjectionOnto_eq_of_mem_left z m
  have hnorm (z : S) : ‖p + (z : E)‖ ^ 2 = ‖p‖ ^ 2 + ‖z‖ ^ 2 := by
    rw [norm_add_sq_real, hp, mul_zero, add_zero]
    rfl
  change _ ↔ ∃ w : S, ⟪w, v⟫_ℝ = 0 ∧ u = ‖p‖ ^ 2 + r ^ 2 / ‖v‖ ^ 2 + ‖w‖ ^ 2
  simp only [← hdot, hnorm]
  constructor
  · rintro ⟨z, hz, hu⟩
    obtain ⟨w, hw, rfl⟩ := (directional_residual_iff v z r hv).mp hz
    refine ⟨w, hw, ?_⟩
    rw [← hu, directional_residual_norm_sq v w r hv hw, add_assoc]
  · rintro ⟨w, hw, rfl⟩
    refine ⟨(r / ‖v‖ ^ 2) • v + w, (directional_residual_iff v _ r hv).mpr ⟨w, hw, rfl⟩, ?_⟩
    rw [directional_residual_norm_sq v w r hv hw, add_assoc]

theorem directional_norm_range_nonzero (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) (r u : ℝ) (hp : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0)
    (hv : S.orthogonalProjectionOnto m ≠ 0) :
    (∃ z : S, ⟪(z : E), m⟫_ℝ = r ∧ ‖p + z‖ ^ 2 = u) ↔
      let floor := ‖p‖ ^ 2 + r ^ 2 / ‖S.orthogonalProjectionOnto m‖ ^ 2
      u = floor ∨ (floor < u ∧ ∃ w : S, w ≠ 0 ∧ ⟪w, S.orthogonalProjectionOnto m⟫_ℝ = 0) := by
  rw [directional_norm_range S p m r u hp hv]
  dsimp only
  set floor := ‖p‖ ^ 2 + r ^ 2 / ‖S.orthogonalProjectionOnto m‖ ^ 2
  constructor
  · rintro ⟨w, horth, hu⟩
    by_cases hw : w = 0
    · left
      simpa [hw] using hu
    · right
      refine ⟨?_, w, hw, horth⟩
      rw [hu]
      exact lt_add_of_pos_right _ (pow_pos (norm_pos_iff.mpr hw) _)
  · rintro (rfl | ⟨hu, w, hw, horth⟩)
    · exact ⟨0, inner_zero_left _, by simp⟩
    · obtain ⟨y, hy, hy'⟩ := orthogonal_sqNorm_realized hw horth (sub_nonneg.mpr hu.le)
      refine ⟨y, hy, ?_⟩
      rw [hy']
      ring

theorem directional_norm_range_zero (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) (r u : ℝ) (hp : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0)
    (hv : S.orthogonalProjectionOnto m = 0) :
    (∃ z : S, ⟪(z : E), m⟫_ℝ = r ∧ ‖p + z‖ ^ 2 = u) ↔
      r = 0 ∧ (u = ‖p‖ ^ 2 ∨ (‖p‖ ^ 2 < u ∧ ∃ w : S, w ≠ 0)) := by
  have hdot (z : S) : ⟪(z : E), m⟫_ℝ = 0 := by
    rw [← S.inner_orthogonalProjectionOnto_eq_of_mem_left, hv, inner_zero_right]
  have hnorm (z : S) : ‖p + (z : E)‖ ^ 2 = ‖p‖ ^ 2 + ‖z‖ ^ 2 := by
    rw [norm_add_sq_real, hp, mul_zero, add_zero]
    rfl
  simp only [hdot, hnorm, eq_comm (a := 0) (b := r)]
  constructor
  · rintro ⟨z, hr, hu⟩
    refine ⟨hr, ?_⟩
    by_cases hz : z = 0
    · left
      simpa [hz] using hu.symm
    · right
      exact ⟨hu ▸ lt_add_of_pos_right _ (pow_pos (norm_pos_iff.mpr hz) _), z, hz⟩
  · rintro ⟨hr, rfl | ⟨hu, w, hw⟩⟩
    · exact ⟨0, hr, by simp⟩
    · obtain ⟨y, _, hy⟩ := orthogonal_sqNorm_realized (v := (0 : S)) hw
        (inner_zero_right _) (sub_nonneg.mpr hu.le)
      refine ⟨y, hr, ?_⟩
      rw [hy]
      ring

end GradientSelection
