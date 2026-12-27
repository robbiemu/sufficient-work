module

public import SharedAxes.Floors
public import SharedAxes.SelectorLift

/-! One fixed choice of outer axes and invertible inner gauge, followed by arbitrary coupled
adjacent ternary draws with both products unbiased. -/

@[expose] public section

namespace SharedAxes

open Matrix GaugeFloors.Stochastic

variable {m k a b n : ℕ}

theorem gauge_product (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin n) ℝ)
    (P : Axes m) (Q : Axes n) (G : InnerGauge k) :
    (P.valᵀ * A * G.val) * (G.inv * B * Q.val) = inAxes P (A * B) Q := by
  simp only [inAxes, Matrix.mul_assoc, ← Matrix.mul_assoc G.val G.inv, G.val_inv, Matrix.one_mul]

/-- The three scoped code matrices share one atom index and one rounded weight. The center
equalities retain the supplied factors, including their original inner dimension. -/
structure Policy (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) where
  output : Axes m
  rightOne : Axes a
  rightTwo : Axes b
  gauge : InnerGauge k
  X : Matrix (Fin m) (Fin k) ℝ
  Y : Matrix (Fin k) (Fin a) ℝ
  Z : Matrix (Fin k) (Fin b) ℝ
  weight_eq : X = output.valᵀ * A * gauge.val
  inputOne_eq : Y = gauge.inv * B * rightOne.val
  inputTwo_eq : Z = gauge.inv * D * rightTwo.val
  weight_unit : UnitEntries X
  inputOne_unit : UnitEntries Y
  inputTwo_unit : UnitEntries Z
  atoms : Type
  [finiteAtoms : Fintype atoms]
  law : Law atoms
  weight : Rounding law X
  inputOne : Rounding law Y
  inputTwo : Rounding law Z
  meanOne : ProductMean (inAxes output (A * B) rightOne) weight inputOne
  meanTwo : ProductMean (inAxes output (A * D) rightTwo) weight inputTwo

attribute [instance] Policy.finiteAtoms

namespace Policy

variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ} (π : Policy A B D)

noncomputable def lossOne : ℝ := coupledRisk (inAxes π.output (A * B) π.rightOne) π.weight π.inputOne

noncomputable def lossTwo : ℝ := coupledRisk (inAxes π.output (A * D) π.rightTwo) π.weight π.inputTwo

theorem lower_bounds : nuclearFloor (A * B) ≤ π.lossOne ∧ nuclearFloor (A * D) ≤ π.lossTwo :=
  ⟨nuclearFloor_le_risk _ _ _ _ _ π.meanOne, nuclearFloor_le_risk _ _ _ _ _ π.meanTwo⟩

theorem commute_of_attains (ho : π.lossOne = nuclearFloor (A * B))
    (ht : π.lossTwo = nuclearFloor (A * D)) : Commute (gram (A * B)) (gram (A * D)) :=
  (matching_axes_iff_commuting_grams _ _).mp ⟨π.output, π.rightOne, π.rightTwo,
    matching_of_risk_eq_nuclear _ _ _ _ _ π.meanOne ho,
    matching_of_risk_eq_nuclear _ _ _ _ _ π.meanTwo ht⟩

end Policy

end SharedAxes
