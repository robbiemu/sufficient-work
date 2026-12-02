module

public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
public import Mathlib.LinearAlgebra.Projection
public import Mathlib.LinearAlgebra.Isomorphisms
public import Mathlib.Basic.Real.Basic

/-! Extend an equivalence of images to the ambient spaces with matching dimensions. -/

@[expose] public section

namespace GaugeFloors.RectangularOrbit

open LinearMap

variable {W E F : Type*} [AddCommGroup W] [Module ℝ W]
    [AddCommGroup E] [Module ℝ E] [AddCommGroup F] [Module ℝ F]

theorem exists_equiv_extending_subspace [FiniteDimensional ℝ E] [FiniteDimensional ℝ F]
    (S : Submodule ℝ E) (T : Submodule ℝ F) (e : S ≃ₗ[ℝ] T)
    (hd : Module.finrank ℝ E = Module.finrank ℝ F) :
    ∃ H : E ≃ₗ[ℝ] F, ∀ s : S, H s = (e s : F) := by
  obtain ⟨C, hC⟩ := S.exists_isCompl
  obtain ⟨D, hD⟩ := T.exists_isCompl
  have hdim : Module.finrank ℝ C = Module.finrank ℝ D := by
    have he := e.finrank_eq
    have hSC := Submodule.finrank_add_eq_of_isCompl hC
    have hTD := Submodule.finrank_add_eq_of_isCompl hD
    omega
  let H := (S.prodEquivOfIsCompl C hC).symm.trans
    ((e.prodCongr (LinearEquiv.ofFinrankEq _ _ hdim)).trans (T.prodEquivOfIsCompl D hD))
  refine ⟨H, ?_⟩
  intro s
  dsimp [H]
  rw [Submodule.prodEquivOfIsCompl_symm_apply_left]
  simp

/-- Equal kernels induce the canonical equivalence of images, which extends
to an ambient equivalence when the ambient dimensions match. -/
theorem exists_intertwiner_of_ker_eq [FiniteDimensional ℝ E] [FiniteDimensional ℝ F]
    (f : W →ₗ[ℝ] E) (g : W →ₗ[ℝ] F)
    (hker : ker f = ker g) (hd : Module.finrank ℝ E = Module.finrank ℝ F) :
    ∃ H : E ≃ₗ[ℝ] F, ∀ w, H (f w) = g w := by
  let e : range f ≃ₗ[ℝ] range g := f.quotKerEquivRange.symm.trans
    ((Submodule.quotEquivOfEq _ _ hker).trans g.quotKerEquivRange)
  obtain ⟨H, hH⟩ := exists_equiv_extending_subspace _ _ e hd
  refine ⟨H, fun w ↦ ?_⟩
  have h := hH (f.rangeRestrict w)
  change H (f w) = _ at h
  rw [h]
  dsimp [e]
  change ((g.quotKerEquivRange
    (Submodule.quotEquivOfEq _ _ hker (f.quotKerEquivRange.symm ⟨f w, mem_range_self f w⟩)) :
    range g) : F) = g w
  rw [f.quotKerEquivRange_symm_apply_image]
  change ((g.quotKerEquivRange
    (Submodule.quotEquivOfEq _ _ hker (Submodule.Quotient.mk w)) : range g) : F) = g w
  rw [Submodule.quotEquivOfEq_mk, g.quotKerEquivRange_apply_mk]

end GaugeFloors.RectangularOrbit
