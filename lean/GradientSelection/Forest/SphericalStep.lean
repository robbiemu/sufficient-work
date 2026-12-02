module

public import GradientSelection.Forest.Radius
public import GradientSelection.Pairwise.Rotation
public import Mathlib.Geometry.Euclidean.Angle.Unoriented.TriangleInequality

/-!
# Appending one edge to a unit-vector path

Three unit vectors have spherical triangle inequalities and perimeter at most
two pi. Conversely any such angles can be realized with the first two vectors
fixed in dimension at least three. Interpolate in their plane between the two
extreme dots and restore unit length perpendicular to that plane.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open Real InnerProductGeometry
open scoped InnerProductSpace
open GradientSelection.Pairwise

/-- The spherical triangle inequalities in linear form. -/
def TriangleAngles (α θ γ : ℝ) : Prop :=
  α ≤ θ + γ ∧ θ ≤ α + γ ∧ γ ≤ α + θ ∧ α + θ + γ ≤ 2 * π

theorem triangleAngles_of_vectors {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (x y z : V) : TriangleAngles (angle x y) (angle y z) (angle x z) := by
  have h₁ := angle_le_angle_add_angle x z y
  have h₂ := angle_le_angle_add_angle y x z
  have hp := angle_le_angle_add_angle x (-y) z
  rw [angle_neg_right, angle_neg_left] at hp
  rw [angle_comm z y] at h₁
  rw [angle_comm y x] at h₂
  exact ⟨by linarith, h₂, angle_le_angle_add_angle _ _ _, by linarith⟩

private theorem cos_range_of_triangle {α θ γ : ℝ} (hg : γ ∈ Set.Icc 0 π) (h : TriangleAngles α θ γ) :
    cos (α + θ) ≤ cos γ ∧ cos γ ≤ cos (α - θ) := by
  obtain ⟨h₁, h₂, h₃, h₄⟩ := h
  constructor
  · by_cases hle : α + θ ≤ π
    · exact cos_le_cos_of_nonneg_of_le_pi hg.1 hle h₃
    · rw [← cos_two_pi_sub (α + θ)]
      exact cos_le_cos_of_nonneg_of_le_pi hg.1 (by linarith) (by linarith)
  · rw [← cos_abs (α - θ)]
    exact cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) hg.2 (abs_le.mpr ⟨by linarith, by linarith⟩)

private theorem angle_eq_of_dot {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {x y : V} (hx : ‖x‖ = 1) (hy : ‖y‖ = 1) {θ : ℝ} (ht : θ ∈ Set.Icc 0 π)
    (h : ⟪x, y⟫_ℝ = cos θ) : angle x y = θ := by
  apply strictAntiOn_cos.injOn ⟨angle_nonneg _ _, angle_le_pi _ _⟩ ht
  rw [cos_angle, hx, hy, h, one_mul, div_one]

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]

/-- At fixed successive angles, every permitted new endpoint angle occurs,
even when either old endpoint or the new edge is parallel or antiparallel. -/
theorem spherical_step_iff (hd : 3 ≤ Module.finrank ℝ V) {x y : V}
    (hx : ‖x‖ = 1) (hy : ‖y‖ = 1) {θ γ : ℝ}
    (ht : θ ∈ Set.Icc 0 π) (hg : γ ∈ Set.Icc 0 π) :
    (∃ z : V, ‖z‖ = 1 ∧ angle y z = θ ∧ angle x z = γ) ↔
      TriangleAngles (angle x y) θ γ := by
  constructor
  · rintro ⟨z, _, rfl, rfl⟩
    exact triangleAngles_of_vectors _ _ _
  · intro h
    let α := angle x y
    obtain ⟨hlo, hhi⟩ := cos_range_of_triangle hg h
    have ht₀ := sin_nonneg_of_nonneg_of_le_pi ht.1 ht.2
    let f (s : ℝ) := cos α * cos θ + sin α * s
    have hγ : cos γ ∈ Set.Icc (f (- sin θ)) (f (sin θ)) := by
      simpa [f, cos_add, cos_sub, sub_eq_add_neg] using And.intro hlo hhi
    obtain ⟨s, hs, hsγ⟩ := intermediate_value_Icc (neg_le_self ht₀)
      (f := f) (by dsimp [f]; fun_prop) hγ
    obtain ⟨e, he, hye, _⟩ := enlarge_two_dots hd y 0 0 1 (by simp)
    have hye₀ : ⟪y, e⟫_ℝ = 0 := by simpa using hye
    have hey₀ : ⟪e, y⟫_ℝ = 0 := inner_eq_zero_symm.mp hye₀
    let x' := blend (cos α) (sin α) y e
    have hx' : ‖x'‖ = 1 := by
      have hn := norm_blend_sq (cos α) (sin α) y e
      simp only [hy, he, hye₀, one_pow, mul_one, mul_zero, add_zero, cos_sq_add_sin_sq] at hn
      exact (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp (by simpa only [one_pow] using hn)
    have hxy' : ⟪y, x'⟫_ℝ = ⟪y, x⟫_ℝ := by
      rw [real_inner_comm x y, inner_eq_cos_angle_of_norm_eq_one hx hy]
      simp [x', blend, inner_add_right, real_inner_smul_right, hy, hye₀, α]
    obtain ⟨Q, hQy, hQx⟩ := exists_isometry_of_pair_gram (x := y) rfl (hx'.trans hx.symm) hxy'
    let z' := blend (cos θ) s y e
    have hz' : ‖z'‖ ≤ 1 := by
      have hn := norm_blend_sq (cos θ) s y e
      simp only [hy, he, hye₀, one_pow, mul_one, mul_zero, add_zero] at hn
      have hs₂ := sq_le_sq' hs.1 hs.2
      apply (sq_le_sq₀ (norm_nonneg _) zero_le_one).mp
      linarith only [hn, hs₂, cos_sq_add_sin_sq θ, show z' = blend (cos θ) s y e from rfl]
    obtain ⟨z, hz, hyz, hxz⟩ := enlarge_two_dots hd y x' z' 1 hz'
    have hθ : ⟪y, z⟫_ℝ = cos θ := by
      rw [hyz]
      simp [z', blend, inner_add_right, real_inner_smul_right, hy, hye₀]
    have hγ' : ⟪x', z⟫_ℝ = cos γ := by
      rw [hxz, ← hsγ]
      simp [x', z', blend, f, inner_add_right, inner_add_left, real_inner_smul_right,
        real_inner_smul_left, hy, he, hye₀, hey₀, mul_comm]
    have hQz := (Q.norm_map z).trans hz
    refine ⟨Q z, hQz, angle_eq_of_dot hy hQz ht ?_, angle_eq_of_dot hx hQz hg ?_⟩
    · rw [← hQy, Q.inner_map_map, hθ]
    · rw [← hQx, Q.inner_map_map, hγ']

end GradientSelection.Forest
