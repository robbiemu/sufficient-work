module

public import GradientSelection.Centered.Plane
public import GradientSelection.Conditioned.Gram

/-! Exact synthesis of two vectors of given lengths with a prescribed resultant. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Module
open scoped InnerProductSpace

/-- Triangle inequalities are sufficient, including degenerate triangles. -/
theorem two_lengths_in_plane {x y t : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (ht : 0 ≤ t)
    (hxy : x-y ≤ t) (hyx : y-x ≤ t) (htop : t ≤ x+y) :
    ∃ X Y : Plane, ‖X‖ = x ∧ ‖Y‖ = y ∧ ‖X+Y‖ = t := by
  by_cases hx0 : x = 0
  · subst x
    have hty : t = y := by linarith
    have hn : ‖(!₂[y,0] : Plane)‖ = y := by
      apply (sq_eq_sq₀ (norm_nonneg _) hy).mp
      simp [plane_norm_sq]
    exact ⟨0, !₂[y,0], norm_zero, hn, by simpa [hty] using hn⟩
  have hxpos := hx.lt_of_ne' hx0
  let s := (t ^ 2 - x ^ 2 - y ^ 2) / (2*x)
  have hdiff : (x-y)^2 ≤ t^2 := sq_le_sq' (by linarith) hxy
  have hsum : t^2 ≤ (x+y)^2 := (sq_le_sq₀ ht (add_nonneg hx hy)).mpr htop
  have hslo : -y ≤ s := (le_div_iff₀ (by positivity : 0 < 2*x)).mpr (by nlinarith only [hdiff])
  have hshi : s ≤ y := (div_le_iff₀ (by positivity : 0 < 2*x)).mpr (by nlinarith only [hsum])
  have hrad : 0 ≤ y^2-s^2 := sub_nonneg.mpr (sq_le_sq' hslo hshi)
  have hmid : s * (2*x) = t ^ 2 - x ^ 2 - y ^ 2 := div_mul_cancel₀ _ (by positivity)
  let X : Plane := !₂[x,0]
  let Y : Plane := !₂[s,√(y^2-s^2)]
  have hX : ‖X‖ = x := by
    apply (sq_eq_sq₀ (norm_nonneg _) hx).mp
    simp [X, plane_norm_sq]
  have hY : ‖Y‖ = y := by
    apply (sq_eq_sq₀ (norm_nonneg _) hy).mp
    simp [Y, plane_norm_sq, Real.sq_sqrt hrad]
  refine ⟨X, Y, hX, hY, (sq_eq_sq₀ (norm_nonneg _) ht).mp ?_⟩
  rw [norm_add_sq_real, hX, hY, show ⟪X,Y⟫_ℝ = x*s by simp [X, Y, plane_inner]]
  nlinarith only [hmid]

/-- A chosen resultant can have any orientation in the actual residual space. -/
theorem two_lengths_with_sum {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] (hd : 2 ≤ finrank ℝ E) (v : E) {x y : ℝ}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : x-y ≤ ‖v‖) (hyx : y-x ≤ ‖v‖) (htop : ‖v‖ ≤ x+y) :
    ∃ X Y : E, ‖X‖ = x ∧ ‖Y‖ = y ∧ X+Y = v := by
  obtain ⟨X, Y, hX, hY, ht⟩ := two_lengths_in_plane hx hy (norm_nonneg v) hxy hyx htop
  let e : Plane →ₗᵢ[ℝ] E := Conditioned.isometryOfFinrankLE (by simpa using hd)
  have hn : ‖e (X+Y)‖ = ‖v‖ := (e.norm_map _).trans ht
  let Q := (ℝ ∙ (e (X+Y) - v))ᗮ.reflection
  have hQ : Q (e (X+Y)) = v := Submodule.reflection_sub hn
  exact ⟨Q (e X), Q (e Y), (Q.norm_map _).trans ((e.norm_map _).trans hX),
    (Q.norm_map _).trans ((e.norm_map _).trans hY), by simpa using hQ⟩

/-- Choose two permitted radii that form a triangle with the prescribed resultant. -/
theorem split_radii {l u m v t : ℝ} (hl : 0 ≤ l) (hm : 0 ≤ m)
    (hlu : l ≤ u) (hmv : m ≤ v) (ht : 0 ≤ t)
    (hlv : l-v ≤ t) (hmu : m-u ≤ t) (htop : t ≤ u+v) :
    ∃ x y, x ∈ Set.Icc l u ∧ y ∈ Set.Icc m v ∧ x-y ≤ t ∧ y-x ≤ t ∧ t ≤ x+y := by
  by_cases ha : u ≤ v+t
  · by_cases hb : v ≤ u+t
    · exact ⟨u, v, ⟨hlu, le_rfl⟩, ⟨hmv, le_rfl⟩, by linarith, by linarith, htop⟩
    · exact ⟨u, u+t, ⟨hlu, le_rfl⟩, ⟨by linarith, by linarith⟩, by linarith,
        by linarith, by linarith⟩
  · exact ⟨v+t, v, ⟨by linarith, by linarith⟩, ⟨hmv, le_rfl⟩,
      by linarith, by linarith, by linarith⟩

end GradientSelection.Centered
