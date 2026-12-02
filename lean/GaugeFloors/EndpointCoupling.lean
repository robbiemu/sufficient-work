module

public import GaugeFloors.EndpointCoupling.Bernoulli
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A sharp joint endpoint event bound with an explicit finite marginal-preserving law. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors.EndpointCoupling

open Stochastic

variable {I Ω : Type*} [Fintype I] [Fintype Ω]

def bitWeight (b : Bool) : ℝ := if b then 1 else 0

noncomputable def allWeight (x : I → Bool) : ℝ :=
  if ∀ i, x i = true then 1 else 0

theorem probability_all_le_marginal (μ : Law Ω) (choose : Ω → I → Bool) (j : I) :
    μ.expect (fun a ↦ allWeight (choose a)) ≤ μ.expect (fun a ↦ bitWeight (choose a j)) := by
  apply μ.expect_mono
  intro a
  by_cases hall : ∀ i, choose a i = true
  · simp [allWeight, bitWeight, hall]
  · simp [allWeight, bitWeight, hall]
    split <;> norm_num

/-- The distinguished atom selects all endpoints. Other outcomes use residual Bernoulli marginals. -/
def selectAllOrResidual (a : Option (I → Bool)) (j : I) : Bool :=
  a.elim true (· j)

/-- The smallest endpoint marginal is attained as the all-endpoints probability by a finite law. -/
theorem simultaneous_endpoints_attain [Nonempty I] [DecidableEq I] (p : I → ℝ)
    (hp : ∀ i, 0 ≤ p i ∧ p i ≤ 1) :
    ∃ j : I, (∀ i, p j ≤ p i) ∧
      ∃ μ : Law (Option (I → Bool)),
        (∀ i, μ.expect (fun a ↦ bitWeight (selectAllOrResidual a i)) = p i) ∧
        μ.expect (fun a ↦ allWeight (selectAllOrResidual a)) = p j := by
  classical
  obtain ⟨j, hj⟩ := Finite.exists_min p
  let a := p j
  let q (i : I) := (p i - a) / (1 - a)
  have ha0 : 0 ≤ a := (hp j).1
  have ha1 : a ≤ 1 := (hp j).2
  have hq0 (i : I) : 0 ≤ q i := div_nonneg (sub_nonneg.mpr (hj i)) (sub_nonneg.mpr ha1)
  have hq (i : I) : 0 ≤ q i ∧ q i ≤ 1 := by
    refine ⟨hq0 i, ?_⟩
    by_cases ha : a = 1
    · simp [q, ha]
    · have hd : 0 < 1 - a := sub_pos.mpr (lt_of_le_of_ne ha1 ha)
      exact (div_le_iff₀ hd).2 (by linarith [(hp i).2])
  have hqj : q j = 0 := by simp [q, a]
  have hres (i : I) : (1 - a) * q i = p i - a := by
    by_cases ha : a = 1
    · have he : p i = 1 := le_antisymm (hp i).2 (ha ▸ hj i)
      simp [ha, he]
    · change (1 - a) * ((p i - a) / (1 - a)) = p i - a
      exact mul_div_cancel₀ _ (sub_ne_zero.mpr (Ne.symm ha))
  let μ : Law (Option (I → Bool)) :=
    { mass := fun o ↦ o.elim a (fun x ↦ (1 - a) * productWeight q x)
      nonneg := by
        intro o
        cases o
        · exact ha0
        · exact mul_nonneg (sub_nonneg.mpr ha1) (productWeight_nonneg q hq _)
      total := by
        rw [Fintype.sum_option]
        change a + ∑ x, (1 - a) * productWeight q x = 1
        rw [← Finset.mul_sum, productWeight_sum, mul_one]
        ring }
  refine ⟨j, hj, μ, ?_, ?_⟩
  · intro i
    have hone : bitWeight true = 1 := rfl
    simp only [Law.expect, Fintype.sum_option, μ, selectAllOrResidual, Option.elim_none,
      Option.elim_some, hone, mul_one, mul_assoc, ← Finset.mul_sum]
    change a + (1 - a) * (∑ x, productWeight q x * bitWeight (x i)) = p i
    have hm : (∑ x, productWeight q x * bitWeight (x i)) = q i := productWeight_marginal q i
    rw [hm, hres]
    ring
  · have hone : allWeight (selectAllOrResidual (none : Option (I → Bool))) = 1 := by
      simp [allWeight, selectAllOrResidual]
    have hother (x : I → Bool) : allWeight (selectAllOrResidual (some x)) = allWeight x := rfl
    simp only [Law.expect, Fintype.sum_option, μ, Option.elim_none,
      Option.elim_some, hone, hother, mul_one, mul_assoc, ← Finset.mul_sum]
    change a + (1 - a) * (∑ x, productWeight q x * allWeight x) = p j
    have hm : (∑ x, productWeight q x * allWeight x) = ∏ i, q i := productWeight_all q
    rw [hm, Finset.prod_eq_zero (Finset.mem_univ j) hqj, mul_zero, add_zero]

end GaugeFloors.EndpointCoupling
