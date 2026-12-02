module

public import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
public import Mathlib.Analysis.Normed.Module.Normalize
public import Mathlib.Tactic

/-!
# Matching two vectors by one orthogonal map

A Householder reflection sends a vector to any vector of the same length.
After the first vector has been matched, the second reflection fixes it because
its normal is orthogonal to that vector. This includes all dependent and zero pairs.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace
open Submodule

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Two ordered pairs with the same Gram matrix are on one common orthogonal orbit. -/
theorem exists_isometry_of_pair_gram {x y x' y' : V}
    (hx : ‖x‖ = ‖x'‖) (hy : ‖y‖ = ‖y'‖) (hxy : ⟪x, y⟫_ℝ = ⟪x', y'⟫_ℝ) :
    ∃ Q : V ≃ₗᵢ[ℝ] V, Q x = x' ∧ Q y = y' := by
  let R := (ℝ ∙ (x - x'))ᗮ.reflection
  have hRx : R x = x' := Submodule.reflection_sub hx
  let S := (ℝ ∙ (R y - y'))ᗮ.reflection
  have hSy : S (R y) = y' := Submodule.reflection_sub ((R.norm_map y).trans hy)
  have hSx : S x' = x' := by
    apply Submodule.reflection_mem_subspace_eq_self
    rw [Submodule.mem_orthogonal_singleton_iff_inner_left, inner_sub_right]
    rw [← hRx, R.inner_map_map, hxy, hRx, sub_self]
  exact ⟨R.trans S, by simpa only [LinearIsometryEquiv.trans_apply, hRx] using hSx,
    hSy⟩

/-- The manuscript's unit direction, with Mathlib's convention at zero. -/
abbrev unitDirection (x : V) : V := NormedSpace.normalize x

theorem norm_unitDirection {x : V} (hx : x ≠ 0) : ‖unitDirection x‖ = 1 :=
  NormedSpace.norm_normalize hx

theorem norm_smul_unitDirection (x : V) : ‖x‖ • unitDirection x = x :=
  NormedSpace.norm_smul_normalize x

/-- A unit vector can be aligned with a given target, including a zero target. -/
theorem exists_align_unit {e : V} (he : ‖e‖ = 1) (a : V) :
    ∃ Q : V ≃ₗᵢ[ℝ] V, ⟪Q e, a⟫_ℝ = ‖a‖ := by
  by_cases ha : a = 0
  · exact ⟨.refl ℝ V, by simp [ha]⟩
  obtain ⟨Q, hQ, _⟩ := exists_isometry_of_pair_gram (x := e) (x' := unitDirection a)
    (y := (0 : V)) (y' := 0) (he.trans (norm_unitDirection ha).symm) rfl (by simp)
  refine ⟨Q, ?_⟩
  rw [hQ, unitDirection, NormedSpace.normalize, real_inner_smul_left, real_inner_self_eq_norm_sq]
  field_simp

/-- Orthogonal targets can be simultaneously aligned with two orthonormal source vectors. -/
theorem exists_align_orthogonal {e f a b : V} (he : ‖e‖ = 1) (hf : ‖f‖ = 1)
    (hef : ⟪e, f⟫_ℝ = 0) (hab : ⟪a, b⟫_ℝ = 0) :
    ∃ Q : V ≃ₗᵢ[ℝ] V, ⟪Q e, a⟫_ℝ + ⟪Q f, b⟫_ℝ = ‖a‖ + ‖b‖ := by
  by_cases ha : a = 0
  · obtain ⟨Q, h⟩ := exists_align_unit hf b
    exact ⟨Q, by simpa [ha] using h⟩
  by_cases hb : b = 0
  · obtain ⟨Q, h⟩ := exists_align_unit he a
    exact ⟨Q, by simpa [hb] using h⟩
  have huv : ⟪unitDirection a, unitDirection b⟫_ℝ = 0 := by
    simp [unitDirection, NormedSpace.normalize, real_inner_smul_left, real_inner_smul_right, hab]
  obtain ⟨Q, hQa, hQb⟩ := exists_isometry_of_pair_gram
    (he.trans (norm_unitDirection ha).symm) (hf.trans (norm_unitDirection hb).symm)
    (hef.trans huv.symm)
  refine ⟨Q, ?_⟩
  rw [hQa, hQb]
  simp only [unitDirection, NormedSpace.normalize, real_inner_smul_left, real_inner_self_eq_norm_sq]
  field_simp

/-- The area of the parallelogram is the square root of the two-by-two Gram determinant. -/
def gramArea (x y : V) : ℝ := √(‖x‖ ^ 2 * ‖y‖ ^ 2 - ⟪x, y⟫_ℝ ^ 2)

theorem gramArea_nonneg (x y : V) : 0 ≤ gramArea x y := Real.sqrt_nonneg _

theorem sq_gramArea (x y : V) :
    gramArea x y ^ 2 = ‖x‖ ^ 2 * ‖y‖ ^ 2 - ⟪x, y⟫_ℝ ^ 2 := by
  apply Real.sq_sqrt
  obtain ⟨hl, hu⟩ := abs_le.mp (abs_real_inner_le_norm x y)
  have h := sq_le_sq' hl hu
  nlinarith only [h]

end GradientSelection.Pairwise
