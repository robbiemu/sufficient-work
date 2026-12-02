module

public import GaugeFloors.RectangularOrbit.Splitting

/-! Extend the intertwiner to the whole intermediate space by a linear shear. -/

@[expose] public section

namespace GaugeFloors.RectangularOrbit

open LinearMap

variable {W E R : Type*} [AddCommGroup W] [Module ℝ W]
    [AddCommGroup E] [Module ℝ E] [FiniteDimensional ℝ E]
    [AddCommGroup R] [Module ℝ R]

theorem surjective_components_orbit
    (q q' : E →ₗ[ℝ] R) (Y Y' : W →ₗ[ℝ] E)
    (hq : Function.Surjective q) (hq' : Function.Surjective q')
    (hK : q.comp Y = q'.comp Y') (hY : ker Y' = ker Y) :
    ∃ G : E ≃ₗ[ℝ] E, q.comp G.toLinearMap = q' ∧ G.toLinearMap.comp Y' = Y := by
  let P := q.comp Y
  let H := ker P
  let a : H →ₗ[ℝ] ker q := (Y.domRestrict H).codRestrict _ fun z ↦ z.property
  let a' : H →ₗ[ℝ] ker q' := (Y'.domRestrict H).codRestrict _ fun z ↦ by
    change q' (Y' z) = 0
    rw [← LinearMap.comp_apply, ← hK]
    exact z.property
  have hker : ker a' = ker a := by
    ext z
    change a' z = 0 ↔ a z = 0
    rw [← Submodule.coe_eq_zero, ← Submodule.coe_eq_zero]
    change (z : W) ∈ ker Y' ↔ (z : W) ∈ ker Y
    rw [hY]
  have hdim : Module.finrank ℝ (ker q') = Module.finrank ℝ (ker q) := by
    have h1 := q.finrank_range_add_finrank_ker
    have h2 := q'.finrank_range_add_finrank_ker
    rw [range_eq_top.mpr hq, finrank_top] at h1
    rw [range_eq_top.mpr hq', finrank_top] at h2
    omega
  obtain ⟨J, hJ⟩ := exists_intertwiner_of_ker_eq a' a hker hdim
  obtain ⟨e, he, he0⟩ := exists_kernel_image_split q hq
  obtain ⟨e', he', he0'⟩ := exists_kernel_image_split q' hq'
  let u : E →ₗ[ℝ] ker q := (LinearMap.fst ℝ (ker q) R).comp e.symm.toLinearMap
  let u' : E →ₗ[ℝ] ker q' := (LinearMap.fst ℝ (ker q') R).comp e'.symm.toLinearMap
  have hu (z : H) : u (Y z) = a z := by
    have hz : e.symm (Y z) = (a z, 0) := by
      apply e.injective
      rw [e.apply_symm_apply, he0]
      rfl
    exact congrArg Prod.fst hz
  have hu' (z : H) : u' (Y' z) = a' z := by
    have hz : e'.symm (Y' z) = (a' z, 0) := by
      apply e'.injective
      rw [e'.apply_symm_apply, he0']
      rfl
    exact congrArg Prod.fst hz
  let D : W →ₗ[ℝ] ker q := u.comp Y - J.toLinearMap.comp (u'.comp Y')
  have hD : ker P.rangeRestrict ≤ ker D := by
    intro w hw
    have hw' : w ∈ H := by
      change P.rangeRestrict w = 0 at hw
      exact LinearMap.mem_ker.mpr (congrArg Subtype.val hw)
    let z : H := ⟨w, hw'⟩
    change u (Y w) - J (u' (Y' w)) = 0
    have h1 : u (Y w) = a z := hu z
    have h2 : u' (Y' w) = a' z := hu' z
    rw [h1, h2, hJ, sub_self]
  let D₀ := (P.rangeRestrict.liftOfSurjective P.surjective_rangeRestrict) ⟨D, hD⟩
  obtain ⟨C, hC⟩ := (range P).exists_isCompl
  let pr : R →ₗ[ℝ] range P :=
    (LinearMap.fst ℝ (range P) C).comp ((range P).prodEquivOfIsCompl C hC).symm.toLinearMap
  let shift := D₀.comp pr
  have hshift (w : W) : shift (P w) = D w := by
    have hpr : pr (P w) = P.rangeRestrict w := by
      change (((range P).prodEquivOfIsCompl C hC).symm (P w)).1 = _
      exact congrArg Prod.fst (Submodule.prodEquivOfIsCompl_symm_apply_left (range P) C hC (P.rangeRestrict w))
    change D₀ (pr (P w)) = D w
    rw [hpr]
    exact LinearMap.equivOfSurjective_apply P.surjective_rangeRestrict hD
  let G := e'.symm.trans ((J.prodCongr (LinearEquiv.refl ℝ R)).trans ((shear shift).trans e))
  have hcoordinates (w : E) :
      e.symm (G w) = (J (e'.symm w).1 + shift (e'.symm w).2, (e'.symm w).2) := by
    dsimp only [G, LinearEquiv.trans_apply]
    rw [e.symm_apply_apply]
    rfl
  have hqcoord (w : E) : (e.symm w).2 = q w := by
    rw [← he (e.symm w), e.apply_symm_apply]
  have hqcoord' (w : E) : (e'.symm w).2 = q' w := by
    rw [← he' (e'.symm w), e'.apply_symm_apply]
  refine ⟨G, ?_, ?_⟩
  · ext w
    change q (G w) = q' w
    rw [← hqcoord (G w), hcoordinates, hqcoord']
  · ext w
    change G (Y' w) = Y w
    apply e.symm.injective
    have hcommon : q' (Y' w) = P w := (LinearMap.congr_fun hK w).symm
    rw [hcoordinates, hqcoord', hcommon]
    change (J (u' (Y' w)) + shift (P w), P w) = e.symm (Y w)
    apply Prod.ext
    · rw [hshift]
      change J (u' (Y' w)) + (u (Y w) - J (u' (Y' w))) = u (Y w)
      abel
    · exact (hqcoord (Y w)).symm

end GaugeFloors.RectangularOrbit
