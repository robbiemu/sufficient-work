module

public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Int.Cast.Lemmas
public import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The two restrictions on a greedy split of orthogonal sign rows. -/

@[expose] public section
namespace WalshSigns.PaleySplit

open Finset

variable {I J : Type*} [Fintype I] (A : I → J → ℤ)

/-- Number of plus signs at the coordinate, among the current candidates. -/
def positives (j : J) : ℤ := ∑ i, if A i j = 1 then 1 else 0

/-- Unordered pairs distinguished by testing one coordinate. -/
def cuts (j : J) : ℤ := positives A j * (Fintype.card I - positives A j)

private theorem four_cuts (hs : ∀ i j, A i j = 1 ∨ A i j = -1) (j : J) :
    4 * cuts A j = (Fintype.card I : ℤ)^2 - (∑ i, A i j)^2 := by
  have h : ∑ i, A i j = 2 * positives A j - (Fintype.card I : ℤ) := by
    calc
      _ = ∑ i, (2 * (if A i j = 1 then 1 else 0) - 1 : ℤ) := by
        refine sum_congr rfl fun i _ => ?_
        rcases hs i j with h | h <;> rw [h] <;> decide
      _ = _ := by simp only [positives, sum_sub_distrib, ← mul_sum, sum_const,
        card_univ, nsmul_eq_mul, mul_one]
  rw [h]
  unfold cuts
  ring

private theorem ordered_pairs (hs : ∀ i j, A i j = 1 ∨ A i j = -1) (j : J) :
    (∑ i, ∑ k, if A i j = A k j then (0 : ℤ) else 1) = 2 * cuts A j := by
  have h : ∀ i k, 2 * (if A i j = A k j then (0 : ℤ) else 1) =
      1 - A i j * A k j := by
    intro i k
    rcases hs i j with h | h <;> rcases hs k j with g | g <;> rw [h, g] <;> decide
  have sum := four_cuts A hs j
  have e : 2 * (∑ i, ∑ k, if A i j = A k j then (0 : ℤ) else 1) =
      (Fintype.card I : ℤ)^2 - (∑ i, A i j)^2 := by
    simp only [mul_sum, h]
    simp only [sum_sub_distrib, ← mul_sum, ← sum_mul,
      sum_const, card_univ, nsmul_eq_mul, mul_one, pow_two]
  linarith

/-- On the available coordinates each pair disagrees at least δ times. -/
theorem distance_bound (hs : ∀ i j, A i j = 1 ∨ A i j = -1)
    (free : Finset J) (δ : ℤ)
    (sep : ∀ i k, i ≠ k → δ ≤ ∑ j ∈ free, if A i j = A k j then (0 : ℤ) else 1) :
    (Fintype.card I : ℤ) * (Fintype.card I - 1) * δ ≤ 2 * ∑ j ∈ free, cuts A j := by
  classical
  let miss (i k : I) (j : J) := if A i j = A k j then (0 : ℤ) else 1
  calc
    _ = ∑ i : I, ∑ k : I, (δ - if i = k then δ else 0) := by
      simp [sum_sub_distrib]
      ring
    _ ≤ ∑ i, ∑ k, ∑ j ∈ free, miss i k j := by
      refine sum_le_sum fun i _ => sum_le_sum fun k _ => ?_
      by_cases h : i = k
      · subst k
        simp [miss]
      · simpa [h, miss] using sep i k h
    _ = ∑ j ∈ free, ∑ i, ∑ k, miss i k j := by
      simp_rw [show ∀ i, (∑ k, ∑ j ∈ free, miss i k j) =
                              ∑ j ∈ free, ∑ k, miss i k j from fun _ => sum_comm]
      exact sum_comm
    _ = _ := by simp only [miss, ordered_pairs A hs, mul_sum]

variable [Fintype J] [DecidableEq I]

/-- The total squared coordinate sums of the candidate labels. -/
theorem gram_energy
    (gram : ∀ i k, ∑ j, A i j * A k j =
        if i = k then (Fintype.card J : ℤ) else 0) :
    ∑ j, (∑ i, A i j)^2 = (Fintype.card J : ℤ) * Fintype.card I := by
  calc
    _ = ∑ j, ∑ i, ∑ k, A i j * A k j := by
      simp only [pow_two, ← mul_sum, ← sum_mul]
    _ = ∑ i, ∑ k, ∑ j, A i j * A k j := by
      rw [sum_comm]
      exact sum_congr rfl fun _ _ => sum_comm
    _ = _ := by simp [gram, mul_comm]

omit [Fintype J] [DecidableEq I] in
private theorem fixed_energy [Nonempty I] (hs : ∀ i j, A i j = 1 ∨ A i j = -1)
    (used : Finset J) (constant : ∀ j ∈ used, ∀ i k, A i j = A k j) :
    ∑ j ∈ used, (∑ i, A i j)^2 = (used.card : ℤ) * Fintype.card I ^ 2 := by
  obtain ⟨k⟩ := ‹Nonempty I›
  have e (j : J) (hj : j ∈ used) : (∑ i, A i j)^2 = (Fintype.card I : ℤ)^2 := by
    rw [sum_congr rfl (fun i _ => constant j hj i k)]
    rcases hs k j with h | h <;> simp [h]
  rw [sum_congr rfl e, sum_const, nsmul_eq_mul]

/-- Every maximizing coordinate obeys both bounds in the adaptive recurrence.
The used set includes the marked border. The free set may omit further tests. -/
theorem greedy_split [Nonempty I]
    (hs : ∀ i j, A i j = 1 ∨ A i j = -1)
    (gram : ∀ i k, ∑ j, A i j * A k j =
        if i = k then (Fintype.card J : ℤ) else 0)
    (used free : Finset J) (disj : Disjoint used free)
    (constant : ∀ j ∈ used, ∀ i k, A i j = A k j)
    (δ : ℤ) (sep : ∀ i k, i ≠ k →
      δ ≤ ∑ j ∈ free, if A i j = A k j then (0 : ℤ) else 1)
    (j₀ : ↥free) (best : ∀ j ∈ free, cuts A j ≤ cuts A j₀) :
    let n : ℤ := Fintype.card I
    let d : ℤ := Fintype.card J
    let U : ℤ := free.card * cuts A j₀
    used.card * n^2 ≤ d*n ∧
    n * (n-1) * δ ≤ 2*U ∧
    (used.card + (free.card : ℤ)) * n^2 - d*n ≤ 4*U := by
  classical
  intro n d U
  have max_sum : ∑ j ∈ free, cuts A j ≤ U := by
    simpa only [nsmul_eq_mul, U] using
      sum_le_card_nsmul free (cuts A) (cuts A j₀) best
  have h : (used.card : ℤ)*n^2 + ∑ j ∈ free, (∑ i, A i j)^2 ≤ d*n := by
    have h₁ : ∑ j ∈ used ∪ free, (∑ i, A i j)^2 ≤ ∑ j, (∑ i, A i j)^2 :=
      sum_le_univ_sum_of_nonneg (fun _ => sq_nonneg _)
    rw [sum_union disj, fixed_energy A hs used constant, gram_energy A gram] at h₁
    exact h₁
  have hfree : 4 * (∑ j ∈ free, cuts A j) =
      (free.card : ℤ)*n^2 - ∑ j ∈ free, (∑ i, A i j)^2 := by
    rw [mul_sum]
    simp only [four_cuts A hs, sum_sub_distrib, sum_const, nsmul_eq_mul, n]
  refine ⟨le_trans (le_add_of_nonneg_right (sum_nonneg fun _ _ => sq_nonneg _)) h,
    (distance_bound A hs free δ sep).trans (by linarith), ?_⟩
  linarith

end WalshSigns.PaleySplit
