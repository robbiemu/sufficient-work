module

public import GradientSelection.Pairwise.Frames
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Place the components of the two exchange aggregates perpendicular to the common
aggregate on opposite sides of an axis in the plane. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open scoped InnerProductSpace

abbrev Plane := EuclideanSpace ℝ (Fin 2)

variable {E V : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- These are exactly the five Gram data left fixed while the last dot is decreased. -/
structure Flattened (x y z : E) (x' y' z' : V) : Prop where
  norm_x : ‖x'‖ = ‖x‖
  norm_y : ‖y'‖ = ‖y‖
  norm_z : ‖z'‖ = ‖z‖
  xz : ⟪x', z'⟫_ℝ = ⟪x, z⟫_ℝ
  yz : ⟪y', z'⟫_ℝ = ⟪y, z⟫_ℝ
  xy : ⟪x', y'⟫_ℝ ≤ ⟪x, y⟫_ℝ

theorem plane_inner (a b c d : ℝ) :
    ⟪(!₂[a, b] : Plane), !₂[c, d]⟫_ℝ = a*c + b*d := by
  simp [PiLp.inner_apply, Fin.sum_univ_two, mul_comm]

theorem plane_norm_sq (a b : ℝ) : ‖(!₂[a, b] : Plane)‖ ^ 2 = a ^ 2 + b ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, plane_inner]
  ring

private theorem split_axis (e u : E) (he : ‖e‖ = 1) :
    let s := ⟪u, e⟫_ℝ
    let r := u - s • e
    s ^ 2 + ‖r‖ ^ 2 = ‖u‖ ^ 2 := by
  simp only [norm_sub_sq_real, real_inner_smul_right, norm_smul, Real.norm_eq_abs, he,
    mul_one, sq_abs]
  ring

/-- For any triple there is an actual planar triple with the same lengths and dots
against the common aggregate and with no larger exchange dot. -/
theorem exists_planar_flattening (x y z : E) :
    ∃ x' y' z' : Plane, Flattened x y z x' y' z' := by
  by_cases hz : z = 0
  · subst z
    refine ⟨!₂[‖x‖, 0], !₂[-‖y‖, 0], 0, ⟨?_, ?_, by simp, by simp, by simp, ?_⟩⟩
    · apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
      simp [plane_norm_sq]
    · apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
      simp [plane_norm_sq]
    · rw [plane_inner, mul_neg, mul_zero, add_zero]
      exact (abs_le.mp (abs_real_inner_le_norm x y)).1
  let e := Pairwise.unitDirection z
  have he : ‖e‖ = 1 := Pairwise.norm_unitDirection hz
  let s (u : E) := ⟪u, e⟫_ℝ
  let r (u : E) := u - s u • e
  have hzdir : ‖z‖ • e = z := Pairwise.norm_smul_unitDirection z
  have axis (u : E) : ⟪u, z⟫_ℝ = s u * ‖z‖ := by
    conv_lhs => rw [← hzdir, real_inner_smul_right]
    exact mul_comm _ _
  have cross : ⟪r x, r y⟫_ℝ = ⟪x, y⟫_ℝ - s x * s y := by
    change ⟪x - s x • e, y - s y • e⟫_ℝ = _
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right,
      real_inner_self_eq_norm_sq, he, one_pow, mul_one, ← real_inner_comm e y]
    change _ = ⟪x, y⟫_ℝ - ⟪x, e⟫_ℝ * ⟪y, e⟫_ℝ
    dsimp [s]
    ring
  refine ⟨!₂[s x, ‖r x‖], !₂[s y, -‖r y‖], !₂[‖z‖, 0], ⟨?_, ?_, ?_, ?_, ?_, ?_⟩⟩
  · exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
      ((plane_norm_sq _ _).trans (split_axis e x he))
  · apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    rw [plane_norm_sq, neg_sq]
    exact split_axis e y he
  · apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    simp [plane_norm_sq]
  · simp [plane_inner, axis]
  · simp [plane_inner, axis]
  · have hl := (abs_le.mp (abs_real_inner_le_norm (r x) (r y))).1
    rw [cross] at hl
    rw [plane_inner, mul_neg]
    linarith

end GradientSelection.Centered
