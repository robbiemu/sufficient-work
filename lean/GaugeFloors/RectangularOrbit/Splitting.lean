module

public import GaugeFloors.RectangularOrbit.Extension

/-! Split a surjective linear map into its kernel and its image coordinate. -/

@[expose] public section

namespace GaugeFloors.RectangularOrbit

open LinearMap

variable {E R : Type*} [AddCommGroup E] [Module ℝ E]
    [AddCommGroup R] [Module ℝ R]

theorem exists_kernel_image_split (q : E →ₗ[ℝ] R) (hq : Function.Surjective q) :
    ∃ e : (ker q × R) ≃ₗ[ℝ] E,
      (∀ z, q (e z) = z.2) ∧ (∀ k : ker q, e (k, 0) = (k : E)) := by
  obtain ⟨s, hs⟩ := q.exists_rightInverse_of_surjective (range_eq_top.mpr hq)
  have hsq (r : R) : q (s r) = r := LinearMap.congr_fun hs r
  let lin : ker q × R →ₗ[ℝ] E := (ker q).subtype.coprod s
  have hlin (k : ker q) (r : R) : lin (k, r) = (k : E) + s r := rfl
  have hq_lin (z : ker q × R) : q (lin z) = z.2 := by
    rcases z with ⟨k, r⟩
    rw [hlin, map_add, mem_ker.mp k.property, hsq, zero_add]
  have hbij : Function.Bijective lin := by
    constructor
    · rintro ⟨k, r⟩ ⟨k', r'⟩ h
      have hr : r = r' := (hq_lin (k, r)).symm.trans ((congrArg q h).trans (hq_lin (k', r')))
      subst r'
      rw [hlin, hlin] at h
      exact Prod.ext (Subtype.ext (add_right_cancel h)) rfl
    · intro x
      let k : ker q := ⟨x - s (q x), mem_ker.mpr (by rw [map_sub, hsq, sub_self])⟩
      exact ⟨(k, q x), by rw [hlin]; exact sub_add_cancel _ _⟩
  refine ⟨LinearEquiv.ofBijective lin hbij, hq_lin, fun k ↦ ?_⟩
  change lin (k, 0) = k
  simp [hlin]

/-- Adding a linear function of the second coordinate to the first is reversible. -/
def shear (f : R →ₗ[ℝ] E) : (E × R) ≃ₗ[ℝ] E × R where
  toFun p := (p.1 + f p.2, p.2)
  invFun p := (p.1 - f p.2, p.2)
  left_inv p := by ext <;> simp
  right_inv p := by ext <;> simp
  map_add' p q := by ext <;> simp [map_add, add_assoc, add_left_comm, add_comm]
  map_smul' r p := by ext <;> simp [smul_add]

end GaugeFloors.RectangularOrbit
