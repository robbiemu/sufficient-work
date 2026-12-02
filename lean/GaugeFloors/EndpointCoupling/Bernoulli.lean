module

public import GaugeFloors.Stochastic.Law
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Tactic.Linarith

/-! Exact finite product weights for arbitrary Bernoulli marginals. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors.EndpointCoupling

variable {I : Type*} [Fintype I]

def coinWeight (q : I → ℝ) (i : I) (b : Bool) : ℝ :=
  if b then q i else 1 - q i

noncomputable def productWeight (q : I → ℝ) (x : I → Bool) : ℝ :=
  ∏ i, coinWeight q i (x i)

theorem productWeight_nonneg (q : I → ℝ) (hq : ∀ i, 0 ≤ q i ∧ q i ≤ 1) (x : I → Bool) :
    0 ≤ productWeight q x := by
  unfold productWeight
  apply Finset.prod_nonneg
  intro i _
  cases hi : x i
  · simpa [coinWeight, hi] using sub_nonneg.mpr (hq i).2
  · simpa [coinWeight, hi] using (hq i).1

variable [DecidableEq I]

theorem productWeight_sum (q : I → ℝ) : ∑ x, productWeight q x = 1 := by
  unfold productWeight
  rw [← Fintype.prod_sum]
  have he (i : I) : ∑ b : Bool, coinWeight q i b = 1 := by simp [coinWeight, Fintype.univ_bool]
  simp only [he, Finset.prod_const_one]

theorem productWeight_marginal (q : I → ℝ) (j : I) :
    (∑ x, productWeight q x * (if x j then (1 : ℝ) else 0)) = q j := by
  classical
  let weight (i : I) (b : Bool) := if i = j ∧ b = false then 0 else coinWeight q i b
  have hterm (x : I → Bool) : productWeight q x * (if x j then (1 : ℝ) else 0) =
      ∏ i, weight i (x i) := by
    cases hx : x j
    · have hz : weight j (x j) = 0 := by simp [weight, hx]
      rw [Finset.prod_eq_zero (Finset.mem_univ j) hz]
      simp
    · simp only [↓reduceIte, mul_one, productWeight]
      refine Finset.prod_congr rfl fun i _ ↦ ?_
      by_cases hij : i = j
      · subst i
        simp [weight, hx]
      · simp [weight, hij]
  have hsum (i : I) : (∑ b : Bool, weight i b) = if i = j then q i else 1 := by
    by_cases hi : i = j <;> simp [weight, hi, coinWeight, Fintype.univ_bool]
  simp_rw [hterm]
  rw [← Fintype.prod_sum]
  simp only [hsum]
  rw [Finset.prod_eq_single j]
  · simp
  · intro i _ hi
    exact ite_eq_right hi
  · simp

theorem productWeight_all (q : I → ℝ) :
    (∑ x, productWeight q x * (if ∀ i, x i = true then (1 : ℝ) else 0)) =
      ∏ i, q i := by
  classical
  let one : I → Bool := fun _ ↦ true
  rw [Finset.sum_eq_single one]
  · simp [one, productWeight, coinWeight]
  · intro x _ hx
    have hn : ¬ ∀ i, x i = true := fun h ↦ hx (funext h)
    simp [hn]
  · simp

end GaugeFloors.EndpointCoupling
