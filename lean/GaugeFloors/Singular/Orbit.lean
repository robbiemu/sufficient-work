module

public import GaugeFloors.RectangularOrbit
public import GaugeFloors.Rotations.Orbit
import Mathlib.Tactic.Linarith

/-! On a nonzero planar product, the ranks determine the first image and
second kernel. The rectangular orbit theorem then supplies the inner gauge. -/

@[expose] public section

namespace GaugeFloors.Singular

open Matrix LinearMap Module FixedGridQuantization

private theorem singular_range_dimension {A : M₂} (ha : A ≠ 0) (hd : A.det = 0) :
    finrank ℝ (range A.toLin') = 1 := by
  have hb : range A.toLin' ≠ ⊥ := by
    intro h
    apply ha
    exact Matrix.toLin'.injective (by simpa using range_eq_bot.mp h)
  have ht : range A.toLin' ≠ ⊤ := by
    intro h
    have hu : IsUnit A := Matrix.mulVec_surjective_iff_isUnit.mp (range_eq_top.mp h)
    exact ((Matrix.isUnit_iff_isUnit_det A).mp hu).ne_zero hd
  have h₁ := Submodule.finrank_lt_finrank_of_lt (bot_lt_iff_ne_bot.mpr hb)
  have h₂ := Submodule.finrank_lt_finrank_of_lt (lt_top_iff_ne_top.mpr ht)
  simp at h₁ h₂
  omega

private theorem product_range {X Y : M₂} (hp : X*Y ≠ 0) (hd : X.det = 0) :
    range (X*Y).toLin' = range X.toLin' := by
  have hx : X ≠ 0 := fun h ↦ hp (by rw [h, zero_mul])
  refine Submodule.eq_of_le_of_finrank_eq (by rw [Matrix.toLin'_mul]; exact range_comp_le_range ..) ?_
  rw [singular_range_dimension hp (by simp [hd]), singular_range_dimension hx hd]

private theorem product_kernel {X Y : M₂} (hp : X*Y ≠ 0) (hd : Y.det = 0) :
    ker Y.toLin' = ker (X*Y).toLin' := by
  have hy : Y ≠ 0 := fun h ↦ hp (by rw [h, mul_zero])
  refine Submodule.eq_of_le_of_finrank_eq (by rw [Matrix.toLin'_mul]; exact ker_le_ker_comp ..) ?_
  have h₁ := Y.toLin'.finrank_range_add_finrank_ker
  have h₂ := (X*Y).toLin'.finrank_range_add_finrank_ker
  rw [singular_range_dimension hy hd] at h₁
  rw [singular_range_dimension hp (by simp [hd])] at h₂
  omega

/-- Two exact pairs with the same nonzero product and the same two
invertibility statuses are related by an actual invertible planar gauge. -/
theorem inner_gauge_of_rank_pattern {A B X Y : M₂} (h : A*B = X*Y) (hne : A*B ≠ 0)
    (hx : A.det = 0 ↔ X.det = 0) (hy : B.det = 0 ↔ Y.det = 0) :
    ∃ G : M₂, IsUnit G.det ∧ A*G = X ∧ G⁻¹*B = Y := by
  have horb := rectangular_inner_orbit_iff A.toLin' X.toLin' B.toLin' Y.toLin'
    (by simpa only [← Matrix.toLin'_mul] using congrArg Matrix.toLin' h)
  have him : range A.toLin' = range X.toLin' := by
    by_cases ha : A.det = 0
    · rw [← product_range hne ha, h, product_range (h ▸ hne) (hx.mp ha)]
    · have topRange {C : M₂} (hc : C.det ≠ 0) : range C.toLin' = ⊤ :=
        range_eq_top.mpr (Matrix.mulVec_surjective_iff_isUnit.mpr <|
          C.isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr hc))
      rw [topRange ha, topRange (fun hh ↦ ha (hx.mpr hh))]
  have hker : ker B.toLin' = ker Y.toLin' := by
    by_cases hb : B.det = 0
    · rw [product_kernel hne hb, h, ← product_kernel (h ▸ hne) (hy.mp hb)]
    · have botKer {C : M₂} (hc : C.det ≠ 0) : ker C.toLin' = ⊥ :=
        ker_eq_bot.mpr (Matrix.mulVec_injective_iff_isUnit.mpr <|
          C.isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr hc))
      rw [botKer hb, botKer (fun hh ↦ hb (hy.mpr hh))]
  obtain ⟨g,hg,hg'⟩ := horb.mpr ⟨him,hker⟩
  let G : M₂ := g.toLinearMap.toMatrix'
  have hG : IsUnit G.det := by
    apply Matrix.isUnit_det_of_left_inverse (B := g.symm.toLinearMap.toMatrix')
    apply Matrix.toLin'.injective
    rw [Matrix.toLin'_mul, Matrix.toLin'_toMatrix', Matrix.toLin'_toMatrix', Matrix.toLin'_one]
    apply LinearMap.ext
    intro x
    exact g.symm_apply_apply x
  have hGY : G*Y = B := Matrix.toLin'.injective (by
    rw [Matrix.toLin'_mul, Matrix.toLin'_toMatrix']; exact hg')
  refine ⟨G,hG, Matrix.toLin'.injective (by
    rw [Matrix.toLin'_mul, Matrix.toLin'_toMatrix']; exact hg), ?_⟩
  rw [← hGY, Matrix.nonsing_inv_mul_cancel_left G Y hG]

/-- An actual outer rotation and invertible inner gauge of the supplied pair.
Both the rotated target and its rounded code product are recorded. -/
def SuppliedOutput (A B T Z : M₂) : Prop :=
  ∃ (L R : O₂) (G : M₂), IsUnit G.det ∧ T = (L : M₂) * (A*B) * (R : M₂)ᵀ ∧
    Z = roundMatrix ((L : M₂)*A*G) * roundMatrix (G⁻¹*(B*(R : M₂)ᵀ))

def suppliedLosses (A B : M₂) : Set ℝ :=
  {e | ∃ T Z, SuppliedOutput A B T Z ∧ matrixLoss T Z = e}

theorem output_of_rank_pattern {A B X Y : M₂} (horb : OuterOrbit (A*B) (X*Y)) (hne : A*B ≠ 0)
    (hx : A.det = 0 ↔ X.det = 0) (hy : B.det = 0 ↔ Y.det = 0) :
    SuppliedOutput A B (X*Y) (roundMatrix X * roundMatrix Y) := by
  obtain ⟨L,R,hr⟩ := horb
  have hp : ((L : M₂)*A)*(B*(R : M₂)ᵀ) = X*Y := by simpa only [Matrix.mul_assoc] using hr.symm
  have hne' : ((L : M₂)*A)*(B*(R : M₂)ᵀ) ≠ 0 := by
    intro h
    apply hne
    have hh := congrArg (fun M : M₂ ↦ (L : M₂)ᵀ*M*(R : M₂)) h
    simpa only [Matrix.mul_assoc, ortho_transpose_mul, Matrix.mul_one, Matrix.mul_zero, Matrix.zero_mul,
      ← Matrix.mul_assoc (L : M₂)ᵀ, Matrix.one_mul] using hh
  have ho (U : O₂) : (U : M₂).det ≠ 0 :=
    (Matrix.det_ne_zero_of_left_inverse (ortho_transpose_mul U))
  obtain ⟨G,hu,h₁,h₂⟩ := inner_gauge_of_rank_pattern hp hne'
    (by simpa [Matrix.det_mul, ho] using hx) (by simpa [Matrix.det_mul, ho] using hy)
  exact ⟨L,R,G,hu,hr,by rw [h₁,h₂]⟩

end GaugeFloors.Singular
