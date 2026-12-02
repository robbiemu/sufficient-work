module

public import GradientSelection.Pairwise.Frames
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# The two-dimensional orthogonal Procrustes calculation

Rotate an orthonormal source frame and its coefficient vectors through the same angle.
The objective, total squared length, and Gram area are invariant. At a right angle
the off-diagonal Gram entry has changed sign, so an intermediate rotation makes the
coefficient vectors orthogonal. The two Householder reflections then realize the maximum.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

def blend (c s : ℝ) (a b : V) : V := c • a + s • b

theorem norm_smul_sq (c : ℝ) (a : V) : ‖c • a‖ ^ 2 = c ^ 2 * ‖a‖ ^ 2 := by
  rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]

theorem norm_blend_sq (c s : ℝ) (a b : V) :
    ‖blend c s a b‖ ^ 2 = c ^ 2 * ‖a‖ ^ 2 + s ^ 2 * ‖b‖ ^ 2 + 2*c*s*⟪a, b⟫_ℝ := by
  rw [blend, norm_add_sq_real, norm_smul_sq, norm_smul_sq, real_inner_smul_left,
    real_inner_smul_right]
  ring

private theorem inner_rotated (c s : ℝ) (a b : V) :
    ⟪blend c s a b, blend (-s) c a b⟫_ℝ =
      c*s*(‖b‖ ^ 2 - ‖a‖ ^ 2) + (c ^ 2 - s ^ 2)*⟪a, b⟫_ℝ := by
  simp only [blend, inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
    real_inner_self_eq_norm_sq, real_inner_comm b a]
  ring

private theorem exists_diagonalizing_rotation (a b : V) :
    ∃ c s : ℝ, c ^ 2 + s ^ 2 = 1 ∧ ⟪blend c s a b, blend (-s) c a b⟫_ℝ = 0 := by
  let h (θ : ℝ) := Real.cos θ * Real.sin θ * (‖b‖ ^ 2 - ‖a‖ ^ 2) +
    (Real.cos θ ^ 2 - Real.sin θ ^ 2) * ⟪a, b⟫_ℝ
  have hc : Continuous h := by dsimp [h]; fun_prop
  have h0 : h 0 = ⟪a, b⟫_ℝ := by simp [h]
  have hπ : h (Real.pi/2) = -⟪a, b⟫_ℝ := by simp [h]
  have hz : (0 : ℝ) ∈ Set.range h := by
    rcases le_total 0 (⟪a, b⟫_ℝ) with hab | hab
    · apply intermediate_value_univ (Real.pi/2) 0 hc
      exact ⟨by simpa [hπ] using hab, by simpa [h0] using hab⟩
    · apply intermediate_value_univ 0 (Real.pi/2) hc
      exact ⟨by simpa [h0] using hab, by simpa [hπ] using hab⟩
  obtain ⟨θ, hθ⟩ := hz
  exact ⟨_, _, Real.cos_sq_add_sin_sq θ, (inner_rotated _ _ a b).trans hθ⟩

private theorem total_sq_invariant {c s : ℝ} (hcs : c ^ 2 + s ^ 2 = 1) (a b : V) :
    ‖blend c s a b‖ ^ 2 + ‖blend (-s) c a b‖ ^ 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
  rw [norm_blend_sq, norm_blend_sq]
  linear_combination (‖a‖ ^ 2 + ‖b‖ ^ 2) * hcs

private theorem area_invariant {c s : ℝ} (hcs : c ^ 2 + s ^ 2 = 1) (a b : V) :
    gramArea (blend c s a b) (blend (-s) c a b) = gramArea a b := by
  unfold gramArea
  congr 1
  rw [norm_blend_sq, norm_blend_sq, inner_rotated]
  calc _ = (c ^ 2 + s ^ 2) ^ 2 * (‖a‖ ^ 2 * ‖b‖ ^ 2 - ⟪a, b⟫_ℝ ^ 2) := by ring
       _ = _ := by rw [hcs]; ring

private theorem rotated_frame {c s : ℝ} (hcs : c ^ 2 + s ^ 2 = 1) {e f : V}
    (he : ‖e‖ = 1) (hf : ‖f‖ = 1) (hef : ⟪e, f⟫_ℝ = 0) :
    ‖blend c s e f‖ = 1 ∧ ‖blend (-s) c e f‖ = 1 ∧
      ⟪blend c s e f, blend (-s) c e f⟫_ℝ = 0 := by
  have h₁ := norm_blend_sq c s e f
  have h₂ := norm_blend_sq (-s) c e f
  rw [he, hf, hef] at h₁ h₂
  refine ⟨?_, ?_, ?_⟩
  · nlinarith only [h₁, hcs, norm_nonneg (blend c s e f)]
  · nlinarith only [h₂, hcs, norm_nonneg (blend (-s) c e f)]
  · simp [inner_rotated, he, hf, hef]

private theorem objective_invariant {c s : ℝ} (hcs : c ^ 2 + s ^ 2 = 1)
    (Q : V ≃ₗᵢ[ℝ] V) (e f a b : V) :
    ⟪Q (blend c s e f), blend c s a b⟫_ℝ +
      ⟪Q (blend (-s) c e f), blend (-s) c a b⟫_ℝ = ⟪Q e, a⟫_ℝ + ⟪Q f, b⟫_ℝ := by
  simp only [blend, map_add, map_smul, inner_add_left, inner_add_right, real_inner_smul_left,
    real_inner_smul_right]
  linear_combination (⟪Q e, a⟫_ℝ + ⟪Q f, b⟫_ℝ) * hcs

/-- The maximum attained on an orthonormal source frame is the two-vector nuclear norm.
The proof also works when one or both output coefficients vanish. -/
theorem orthonormal_support {e f : V} (he : ‖e‖ = 1) (hf : ‖f‖ = 1)
    (hef : ⟪e, f⟫_ℝ = 0) (a b : V) :
    IsGreatest (Set.range (fun Q : V ≃ₗᵢ[ℝ] V => ⟪Q e, a⟫_ℝ + ⟪Q f, b⟫_ℝ))
      (√(‖a‖ ^ 2 + ‖b‖ ^ 2 + 2 * gramArea a b)) := by
  obtain ⟨c, s, hcs, hab⟩ := exists_diagonalizing_rotation a b
  let a' := blend c s a b
  let b' := blend (-s) c a b
  let e' := blend c s e f
  let f' := blend (-s) c e f
  obtain ⟨he', hf', hef'⟩ := rotated_frame hcs he hf hef
  have ha : gramArea a b = ‖a'‖ * ‖b'‖ := by
    rw [← area_invariant hcs a b, gramArea, hab, zero_pow (by decide : 2 ≠ 0), sub_zero,
      ← mul_pow, Real.sqrt_sq (by positivity)]
  have hr : √(‖a‖ ^ 2 + ‖b‖ ^ 2 + 2 * gramArea a b) = ‖a'‖ + ‖b'‖ := by
    rw [← total_sq_invariant hcs a b, ha]
    change √(‖a'‖ ^ 2 + ‖b'‖ ^ 2 + 2 * (‖a'‖ * ‖b'‖)) = _
    rw [show ‖a'‖ ^ 2 + ‖b'‖ ^ 2 + 2 * (‖a'‖ * ‖b'‖) = (‖a'‖ + ‖b'‖) ^ 2 by ring,
      Real.sqrt_sq (by positivity)]
  rw [hr]
  constructor
  · obtain ⟨Q, hQ⟩ := exists_align_orthogonal he' hf' hef' hab
    exact ⟨Q, (objective_invariant hcs Q e f a b).symm.trans hQ⟩
  · rintro _ ⟨Q, rfl⟩
    change ⟪Q e, a⟫_ℝ + ⟪Q f, b⟫_ℝ ≤ _
    rw [← objective_invariant hcs Q e f a b]
    change ‖e'‖ = 1 at he'
    change ‖f'‖ = 1 at hf'
    exact add_le_add (by simpa only [Q.norm_map, he', one_mul] using real_inner_le_norm (Q e') a')
      (by simpa only [Q.norm_map, hf', one_mul] using real_inner_le_norm (Q f') b')

end GradientSelection.Pairwise
