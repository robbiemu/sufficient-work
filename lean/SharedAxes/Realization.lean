module

public import SharedAxes.Policy
public import SharedAxes.ImageAxes
public import SharedAxes.KernelScale

/-! In image-adapted axes, a single original-width gauge realizes both entrywise bounds. -/

@[expose] public section

namespace SharedAxes

open Matrix GaugeFloors.Stochastic

variable {m k a b n : ℕ}

private theorem unit_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n)
    (hc : Contraction C) : UnitEntries (inAxes P C Q) :=
  (((axes_contraction P).2.comp hc).comp (axes_contraction Q).1).abs_entry_le_one

/-- Lift the image coordinates to a partial identity, scale both kernel portions by the
same multiplier, and draw the two input matrices together. -/
theorem realize_entry_floors (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (P : Axes m) (Q : Axes a) (R : Axes b)
    (d : Fin m → ℝ) (H : Matrix (Fin k) (Fin m) ℝ)
    (hfix : diagonal d * (P.valᵀ * A) = P.valᵀ * A) (hlift : (P.valᵀ * A) * H = diagonal d) :
    ∃ π : Policy A B D, π.output = P ∧ π.rightOne = Q ∧ π.rightTwo = R ∧
      π.lossOne = entrywiseVarianceFloor (inAxes P (A * B) Q) ∧
      π.lossTwo = entrywiseVarianceFloor (inAxes P (A * D) R) := by
  obtain ⟨p, G₀, hG₀⟩ := lift_to_selector _ d H hfix hlift
  let Y₀ := G₀.inv * B * Q.val
  let Z₀ := G₀.inv * D * R.val
  have hy : p.matrix ℝ * Y₀ = inAxes P (A * B) Q := hG₀ ▸ gauge_product A B P Q G₀
  have hz : p.matrix ℝ * Z₀ = inAxes P (A * D) R := hG₀ ▸ gauge_product A D P R G₀
  obtain ⟨S, hS, hY, hZ⟩ := scale_kernel_rows p Y₀ Z₀
    (hy ▸ unit_inAxes P _ Q hB) (hz ▸ unit_inAxes P _ R hD)
  let G := G₀ * S
  let Y := S.inv * Y₀
  let Z := S.inv * Z₀
  have hx : p.matrix ℝ = P.valᵀ * A * G.val := by
    change _ = (P.valᵀ * A) * (G₀.val * S.val)
    rw [← Matrix.mul_assoc, hG₀, hS]
  have hYg : Y = G.inv * B * Q.val := by
    change S.inv * (G₀.inv * B * Q.val) = (S.inv * G₀.inv) * B * Q.val
    simp only [Matrix.mul_assoc]
  have hZg : Z = G.inv * D * R.val := by
    change S.inv * (G₀.inv * D * R.val) = (S.inv * G₀.inv) * D * R.val
    simp only [Matrix.mul_assoc]
  have htY : p.matrix ℝ * Y = inAxes P (A * B) Q := by rw [hx, hYg, gauge_product]
  have htZ : p.matrix ℝ * Z = inAxes P (A * D) R := by rw [hx, hZg, gauge_product]
  obtain ⟨μ, V, W, hV, hW⟩ := shared_selector_attains p Y Z hY hZ
  rw [htY] at hV
  rw [htZ] at hW
  let π : Policy A B D := {
    output := P, rightOne := Q, rightTwo := R, gauge := G
    X := p.matrix ℝ, Y := Y, Z := Z
    weight_eq := hx, inputOne_eq := hYg, inputTwo_eq := hZg
    weight_unit := p.inRange, inputOne_unit := hY, inputTwo_unit := hZ
    atoms := _, law := μ, weight := p.rounding μ, inputOne := V, inputTwo := W
    meanOne := hV.1, meanTwo := hW.1 }
  exact ⟨π, rfl, rfl, rfl, hV.2, hW.2⟩

end SharedAxes
