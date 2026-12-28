module

public import SharedAxes.Rounding
public import GaugeFloors.RectangularOrbit

/-! Lift a coordinate range through the supplied rectangular factor at its original width. -/

@[expose] public section

namespace SharedAxes

open Matrix LinearMap

variable {m k : ℕ}

abbrev InnerGauge (k : ℕ) := (Matrix (Fin k) (Fin k) ℝ)ˣ

private theorem right_gauge_of_range_eq (X Y : Matrix (Fin m) (Fin k) ℝ)
    (hr : X.toLin'.range = Y.toLin'.range) : ∃ G : InnerGauge k, X * G.val = Y := by
  let Z : (Fin k → ℝ) →ₗ[ℝ] (Fin k → ℝ) := 0
  obtain ⟨g, hg, _⟩ := (GaugeFloors.rectangular_inner_orbit_iff X.toLin' Y.toLin' Z Z
    (by simp [Z])).mpr ⟨hr, rfl⟩
  have hu : IsUnit g.toLinearMap.toMatrix' := LinearMap.isUnit_toMatrix'_iff.mpr
    ((LinearMap.isUnit_iff_ker_eq_bot _).mpr (LinearMap.ker_eq_bot.mpr g.injective))
  obtain ⟨G, hG⟩ := hu
  refine ⟨G, Matrix.toLin'.injective ?_⟩
  rw [Matrix.toLin'_mul, hG, Matrix.toLin'_toMatrix']
  exact hg

private noncomputable def selectorOfEmbedding (d : Fin m → ℝ) (e : {i // d i = 1} ↪ Fin k) :
    RowSelector (Fin m) (Fin k) where
  index i := if h : d i = 1 then some (e ⟨i, h⟩) else none
  unique := by
    intro i j t hi hj
    by_cases hi' : d i = 1
    · by_cases hj' : d j = 1
      · simp [hi'] at hi
        simp [hj'] at hj
        exact congrArg Subtype.val (e.injective (hi.trans hj.symm))
      · simp [hj'] at hj
    · simp [hi'] at hi

private theorem selector_mulVec (d : Fin m → ℝ) (e : {i // d i = 1} ↪ Fin k)
    (x : Fin k → ℝ) (i : Fin m) : ((selectorOfEmbedding d e).matrix ℝ *ᵥ x) i =
      if h : d i = 1 then x (e ⟨i, h⟩) else 0 := by
  by_cases h : d i = 1 <;>
    simp [selectorOfEmbedding, RowSelector.matrix, Matrix.mulVec, dotProduct, h, ite_mul]

/-- Coordinate range means that inactive rows vanish and all active coordinates can be lifted.
The right inverse on those rows proves that there are enough inner coordinates. -/
theorem lift_to_selector (X : Matrix (Fin m) (Fin k) ℝ) (d : Fin m → ℝ)
    (H : Matrix (Fin k) (Fin m) ℝ) (hfix : diagonal d * X = X) (hlift : X * H = diagonal d) :
    ∃ (p : RowSelector (Fin m) (Fin k)) (G : InnerGauge k), X * G.val = p.matrix ℝ := by
  classical
  let I := {i : Fin m // d i = 1}
  let q := (X.submatrix (fun i : I ↦ i.val) _root_.id).toLin'
  have hq : Function.Surjective q := by
    intro y
    let u (i : Fin m) := if hi : d i = 1 then y ⟨i, hi⟩ else 0
    refine ⟨H *ᵥ u, funext fun i ↦ ?_⟩
    change (X *ᵥ (H *ᵥ u)) i.val = y i
    rw [mulVec_mulVec, hlift, mulVec_diagonal, i.property, one_mul]
    simp [u, i.property]
  have hc : Fintype.card I ≤ Fintype.card (Fin k) := by
    simpa using LinearMap.finrank_le_finrank_of_surjective hq
  obtain ⟨e : I ↪ Fin k⟩ := Function.Embedding.nonempty_of_card_le hc
  let p := selectorOfEmbedding d e
  have hX (y : Fin m → ℝ) : y ∈ X.toLin'.range ↔ ∀ i, d i ≠ 1 → y i = 0 := by
    constructor
    · rintro ⟨v, rfl⟩ i hi
      by_contra hv
      apply hi
      apply (mul_eq_right₀ hv).mp
      have he := congrFun (congrArg (fun M ↦ M *ᵥ v) hfix) i
      simpa only [Matrix.toLin'_apply, ← mulVec_mulVec, mulVec_diagonal] using he
    · intro hy
      refine ⟨H *ᵥ y, funext fun i ↦ ?_⟩
      change (X *ᵥ (H *ᵥ y)) i = y i
      rw [mulVec_mulVec, hlift, mulVec_diagonal]
      by_cases hi : d i = 1
      · rw [hi, one_mul]
      · rw [hy i hi, mul_zero]
  have hp (y : Fin m → ℝ) : y ∈ (p.matrix ℝ).toLin'.range ↔ ∀ i, d i ≠ 1 → y i = 0 := by
    constructor
    · rintro ⟨v, rfl⟩ i hi
      exact (selector_mulVec d e v i).trans (dite_eq_right hi)
    · intro hy
      let v := Function.extend e (fun i : I ↦ y i.val) (fun _ ↦ 0)
      refine ⟨v, funext fun i ↦ ?_⟩
      change ((selectorOfEmbedding d e).matrix ℝ *ᵥ v) i = y i
      rw [selector_mulVec]
      split_ifs with hi
      · exact e.injective.extend_apply _ _ ⟨i, hi⟩
      · exact (hy i hi).symm
  obtain ⟨G, hG⟩ := right_gauge_of_range_eq X (p.matrix ℝ)
    (Submodule.ext fun y ↦ (hX y).trans (hp y).symm)
  exact ⟨p, G, hG⟩

end SharedAxes
