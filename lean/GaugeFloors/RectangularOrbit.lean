module

public import GaugeFloors.RectangularOrbit.Compatibility

/-! The fixed-target inner-gauge orbit of an exact rectangular pair. -/

@[expose] public section

namespace GaugeFloors

open LinearMap

variable {U E W : Type*} [AddCommGroup U] [Module ℝ U]
    [AddCommGroup E] [Module ℝ E] [FiniteDimensional ℝ E]
    [AddCommGroup W] [Module ℝ W]

/-- For exact pairs with the same product, the first image and second kernel
are the complete invariants of the invertible inner action. -/
theorem rectangular_inner_orbit_iff
    (X X' : E →ₗ[ℝ] U) (Y Y' : W →ₗ[ℝ] E) (hK : X.comp Y = X'.comp Y') :
    (∃ G : E ≃ₗ[ℝ] E, X.comp G.toLinearMap = X' ∧ G.toLinearMap.comp Y' = Y) ↔
      range X = range X' ∧ ker Y = ker Y' := by
  constructor
  · rintro ⟨G, hX, hY⟩
    have hx (w : E) : X (G w) = X' w := LinearMap.congr_fun hX w
    have hy (w : W) : G (Y' w) = Y w := LinearMap.congr_fun hY w
    constructor
    · ext y
      constructor
      · rintro ⟨w, rfl⟩
        exact ⟨G.symm w, by rw [← hx, G.apply_symm_apply]⟩
      · rintro ⟨w, rfl⟩
        exact ⟨G w, hx w⟩
    · ext w
      change Y w = 0 ↔ Y' w = 0
      rw [← hy w]
      exact ⟨fun h ↦ G.injective (h.trans G.map_zero.symm), fun h ↦ by rw [h, G.map_zero]⟩
  · rintro ⟨hX, hY⟩
    let q := X.rangeRestrict
    let q' : E →ₗ[ℝ] range X := X'.codRestrict _ fun w ↦ hX.symm ▸ mem_range_self X' w
    have hq : Function.Surjective q := X.surjective_rangeRestrict
    have hq' : Function.Surjective q' := by
      intro u
      have hu : (u : U) ∈ range X' := hX ▸ u.property
      obtain ⟨w, hw⟩ := hu
      exact ⟨w, Subtype.ext hw⟩
    have h : q.comp Y = q'.comp Y' := by
      ext w
      exact LinearMap.congr_fun hK w
    obtain ⟨G, hG, hGY⟩ := RectangularOrbit.surjective_components_orbit q q' Y Y'
      hq hq' h hY.symm
    refine ⟨G, ?_, hGY⟩
    ext w
    exact congrArg Subtype.val (LinearMap.congr_fun hG w)

end GaugeFloors
