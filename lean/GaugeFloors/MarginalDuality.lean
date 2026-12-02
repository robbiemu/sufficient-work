module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.Ring

/-! A primal and dual certificate for a fixed finite marginal rounding problem. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors

open Stochastic

variable {Ω I : Type*} [Fintype Ω] [Fintype I]

/-- A dual lower envelope on the positive-mass atoms bounds the expected cost. -/
theorem marginal_dual_lower_bound_on_support (μ : Law Ω) (feature : I → Ω → ℝ)
    (p : I → ℝ) (cost : Ω → ℝ) (base : ℝ) (coeff : I → ℝ)
    (hmarg : ∀ i, μ.expect (feature i) = p i)
    (hdual : ∀ a, 0 < μ.mass a → base + ∑ i, coeff i * feature i a ≤ cost a) :
    base + ∑ i, coeff i * p i ≤ μ.expect cost := by
  calc
    _ = μ.expect (fun a ↦ base + ∑ i, coeff i * feature i a) := by
      rw [μ.expect_add, μ.expect_const, μ.expect_sum]
      simp_rw [μ.expect_smul, hmarg]
    _ ≤ _ := μ.expect_mono_of_pos hdual

/-- Each dual lower envelope bounds the expected cost of every law with its prescribed marginals. -/
theorem marginal_dual_lower_bound (μ : Law Ω) (feature : I → Ω → ℝ)
    (p : I → ℝ) (cost : Ω → ℝ) (base : ℝ) (coeff : I → ℝ)
    (hmarg : ∀ i, μ.expect (feature i) = p i)
    (hdual : ∀ a, base + ∑ i, coeff i * feature i a ≤ cost a) :
    base + ∑ i, coeff i * p i ≤ μ.expect cost :=
  marginal_dual_lower_bound_on_support μ feature p cost base coeff hmarg (fun a _ ↦ hdual a)

/-- An exact matching feasible law and dual objective certify the attained optimum on the supplied atom type. -/
theorem marginal_dual_certifies_minimum (μ : Law Ω) (feature : I → Ω → ℝ)
    (p : I → ℝ) (cost : Ω → ℝ) (base : ℝ) (coeff : I → ℝ)
    (hmarg : ∀ i, μ.expect (feature i) = p i)
    (hdual : ∀ a, base + ∑ i, coeff i * feature i a ≤ cost a)
    (hmatch : μ.expect cost = base + ∑ i, coeff i * p i) :
    IsLeast {r : ℝ | ∃ law : Law Ω,
      (∀ i, law.expect (feature i) = p i) ∧ law.expect cost = r}
      (base + ∑ i, coeff i * p i) := by
  refine ⟨⟨μ, hmarg, hmatch⟩, ?_⟩
  rintro r ⟨law, hlaw, rfl⟩
  exact marginal_dual_lower_bound law feature p cost base coeff hlaw hdual

omit [Fintype I] in
theorem runnerUpPenalty (μ : Law Ω) (event : Ω → Prop) [DecidablePred event]
    (cost : Ω → ℝ) (best penalty : ℝ)
    (hbest : ∀ a, event a → best ≤ cost a)
    (hother : ∀ a, ¬event a → best + penalty ≤ cost a) :
    best + penalty * (1 - μ.expect (fun a ↦ if event a then 1 else 0)) ≤ μ.expect cost := by
  calc
    _ = μ.expect (fun a ↦ best + penalty * (1 - (if event a then 1 else 0))) := by
      rw [μ.expect_add, μ.expect_const, μ.expect_smul, μ.expect_sub, μ.expect_const]
    _ ≤ _ := μ.expect_mono fun a ↦ by
      by_cases ha : event a
      · simpa [ha] using hbest a ha
      · simpa [ha] using hother a ha

end GaugeFloors
