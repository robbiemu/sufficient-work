module

public import GaugeFloors.EndpointCoupling.ProbabilityWitness
public import GaugeFloors.MarginalDuality
import Mathlib.Tactic.Linarith

/-! Global fixed-axis bounds for the probability of the maximum product and its loss penalty. -/

@[expose] public section

namespace GaugeFloors

open FixedGridQuantization Stochastic EndpointCoupling

variable {n Ω : Type*} [Fintype n] [Nonempty n] [DecidableEq n] [Fintype Ω]

/-- The sharp probability for each positive square target, over all exact
factorizations and all finite laws preserving the clipped entry marginals. -/
theorem maximum_product_probability (K : Matrix n n ℝ) (hK : Above K 0) :
    ∃ t : ℝ, 0 < t ∧ IsGreatest {z | FeasiblePositiveFloor K z} t ∧
      ∃ (X Y : Matrix n n ℝ) (μ : Law (EndpointAtoms n)) (U : Rounding μ X) (V : Rounding μ Y),
        X * Y = K ∧ maximumProbability U V = min 1 (√t) := by
  obtain ⟨t, ht, hf⟩ := greatest_floor_of_positive K hK
  obtain ⟨X, Y, μ, U, V, hXY, _, _, hp⟩ := maximumProbability_attain K ht hf
  exact ⟨t, ht, hf, X, Y, μ, U, V, hXY, hp⟩

/-- A lower bound on the expected loss of every coupled law when reaching the
saturated product is necessary to avoid the minimum penalty. -/
theorem maximum_product_loss_penalty {μ : Law Ω} {X Y : Matrix n n ℝ}
    (U : Rounding μ X) (V : Rounding μ Y) {t : ℝ}
    (hf : IsGreatest {z | FeasiblePositiveFloor (X * Y) z} t)
    (best penalty : ℝ) (hp : 0 ≤ penalty)
    (hbest : ∀ A B : Matrix n n ℤ, IntegerTernary A → IntegerTernary B →
      A * B = maximumCode → best ≤ matrixLoss (X * Y) ((A * B).map Int.cast))
    (hgap : ∀ A B : Matrix n n ℤ, IntegerTernary A → IntegerTernary B →
      A * B ≠ maximumCode → best + penalty ≤ matrixLoss (X * Y) ((A * B).map Int.cast)) :
    best + penalty * (1 - min 1 (√t)) ≤
      μ.expect (fun a ↦ matrixLoss (X * Y) ((U.code a * V.code a).map Int.cast)) := by
  have bound := maximumProbability_upper U V hf
  let event (a : Ω) : Prop := U.code a * V.code a = maximumCode
  let cost (a : Ω) : ℝ := matrixLoss (X * Y) ((U.code a * V.code a).map Int.cast)
  calc
    _ ≤ best + penalty * (1 - maximumProbability U V) := by gcongr
    _ ≤ _ := runnerUpPenalty μ event cost best penalty
      (fun a ↦ hbest _ _ (roundedCode_ternary U a) (roundedCode_ternary V a))
      (fun a ↦ hgap _ _ (roundedCode_ternary U a) (roundedCode_ternary V a))

end GaugeFloors
