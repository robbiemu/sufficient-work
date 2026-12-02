module

public import FixedGridQuantization.Channels
public import Mathlib.LinearAlgebra.Matrix.Stochastic
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Tactic.Positivity

/-! Determinant estimates for nonnegative stochastic rows. -/

@[expose] public section

open scoped BigOperators
open Finset

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n]

abbrev RowStochastic (P : Matrix n n ℝ) : Prop := P ∈ Matrix.rowStochastic ℝ n

private theorem abs_sign (σ : Equiv.Perm n) : |((Equiv.Perm.sign σ : ℤ) : ℝ)| = 1 := by
  rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h | h <;> simp [h]

private theorem abs_det_le_sum_permutations (P : Matrix n n ℝ) (h : ∀ i j, 0 ≤ P i j) :
    |P.det| ≤ ∑ σ : Equiv.Perm n, ∏ i, P i (σ i) := by
  rw [← Matrix.det_transpose P, Matrix.det_apply']
  calc
    _ ≤ ∑ σ : Equiv.Perm n, |((Equiv.Perm.sign σ : ℤ) : ℝ) * ∏ i, P i (σ i)| :=
      Finset.abs_sum_le_sum_abs _ _
    _ = _ := by
      refine Finset.sum_congr rfl fun σ _ ↦ ?_
      rw [abs_mul, abs_sign, one_mul, abs_of_nonneg]
      exact Finset.prod_nonneg fun i _ ↦ h i _

theorem rowStochastic_abs_det_le_one (P : Matrix n n ℝ) (h : RowStochastic P) :
    |P.det| ≤ 1 := by
  classical
  calc
    |P.det| ≤ ∑ σ : Equiv.Perm n, ∏ i, P i (σ i) := abs_det_le_sum_permutations P h.1
    _ ≤ ∑ f : n → n, ∏ i, P i (f i) := by
      apply Finset.sum_le_sum_of_injOn (fun σ : Equiv.Perm n ↦ (σ : n → n))
      · exact fun _ _ _ _ he ↦ Equiv.ext (congrFun he)
      · simp
      · simp
      · exact fun f _ _ ↦ Finset.prod_nonneg fun i _ ↦ h.1 i _
    _ = ∏ i, ∑ j, P i j := (Fintype.prod_sum _).symm
    _ = 1 := by simp [Matrix.sum_row_of_mem_rowStochastic h]

omit [Fintype n] in
private theorem perm_restrict_injective (p : n) :
    Function.Injective (fun σ : Equiv.Perm n ↦ fun i : {i : n // i ≠ p} ↦ σ i) := by
  intro σ τ h
  have he (i : n) (hi : i ≠ p) : σ i = τ i := congrFun h ⟨i, hi⟩
  apply Equiv.ext
  intro i
  by_cases hi : i = p
  · subst i
    set j := τ.symm (σ p) with hj
    have hτ : τ j = σ p := τ.apply_symm_apply (σ p)
    have hjeq : j = p := by
      by_contra hne
      exact hne (σ.injective ((he j hne).trans hτ))
    rwa [hjeq, eq_comm] at hτ
  · exact he i hi

/-- Replacing one probability row by a row of ones still gives absolute determinant at most one.
A permutation is determined by its choices on the remaining rows. -/
theorem rowStochastic_abs_det_update_ones_le_one (P : Matrix n n ℝ)
    (h : RowStochastic P) (p : n) : |(P.updateRow p (fun _ ↦ 1)).det| ≤ 1 := by
  classical
  let A := P.updateRow p (fun _ ↦ 1)
  have hA (i j : n) : 0 ≤ A i j := by
    by_cases hi : i = p <;> simp [A, hi, Matrix.updateRow_apply, h.1]
  calc
    |A.det| ≤ ∑ σ : Equiv.Perm n, ∏ i, A i (σ i) := abs_det_le_sum_permutations A hA
    _ = ∑ σ : Equiv.Perm n, ∏ i : {i : n // i ≠ p}, P i (σ i) := by
      refine Finset.sum_congr rfl fun σ _ ↦ ?_
      calc
        ∏ i, A i (σ i) = ∏ i ∈ Finset.univ.erase p, P i (σ i) := by
          rw [← Finset.prod_erase_mul _ _ (Finset.mem_univ p)]
          simp only [A, Matrix.updateRow_self, mul_one]
          refine Finset.prod_congr rfl fun i hi ↦ ?_
          have hne := (Finset.mem_erase.mp hi).1
          simp [Matrix.updateRow_apply, hne]
        _ = _ := Finset.prod_subtype (p := (· ≠ p)) _ (by simp) (fun i ↦ P i (σ i))
    _ ≤ ∑ f : {i : n // i ≠ p} → n, ∏ i : {i : n // i ≠ p}, P i (f i) := by
      apply Finset.sum_le_sum_of_injOn (fun σ : Equiv.Perm n ↦ fun i : {i : n // i ≠ p} ↦ σ i)
      · exact (perm_restrict_injective p).injOn
      · simp
      · simp
      · exact fun f _ _ ↦ Finset.prod_nonneg fun (i : {i : n // i ≠ p}) _ ↦ h.1 i (f i)
    _ = ∏ i : {i : n // i ≠ p}, ∑ j, P i j := (Fintype.prod_sum _).symm
    _ = 1 := by simp [Matrix.sum_row_of_mem_rowStochastic h]

end FixedGridQuantization
