module

public import GaugeFloors.Unclipped.MeanVariance
public import Mathlib.LinearAlgebra.UnitaryGroup
public import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith

/-! Orthogonal singular factors give a trace certificate for the entrywise
variance floor. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open Matrix
open scoped BigOperators

variable {n : Type*} [Fintype n] [DecidableEq n]

private theorem orthogonal_entries (O : Matrix n n ℝ) (hO : O*Oᵀ = 1) :
    UnitEntries O := by
  intro i j
  have hs : ∑ k, (O i k)^2 = 1 := by
    simpa [Matrix.mul_apply, pow_two] using congrArg (fun M : Matrix n n ℝ ↦ M i i) hO
  have hb := Finset.single_le_sum (f := fun k ↦ (O i k)^2) (fun k _ ↦ sq_nonneg (O i k)) (Finset.mem_univ j)
  rw [hs, ← sq_abs] at hb
  exact le_of_sq_le_sq (by simpa using hb) zero_le_one

omit [DecidableEq n] in
theorem trace_gram_frobenius (T : Matrix n n ℝ) :
    trace (Tᵀ*T) = ∑ i, ∑ j, (T i j)^2 := by
  simp only [trace, diag_apply, Matrix.mul_apply, Matrix.transpose_apply, pow_two]
  rw [Finset.sum_comm]

theorem orthogonal_mul {A B : Matrix n n ℝ} (hA : Aᵀ*A=1) (hB : Bᵀ*B=1) :
    (A*B)ᵀ*(A*B)=1 := by
  rw [transpose_mul]
  calc
    _ = Bᵀ*(Aᵀ*A)*B := by simp only [Matrix.mul_assoc]
    _ = _ := by rw [hA,Matrix.mul_one,hB]

theorem orthogonal_frobenius_sq (L R : Matrix n n ℝ) (hL : Lᵀ*L=1) (hR : Rᵀ*R=1)
    (s : n → ℝ) :
    ∑ i, ∑ j, ((L*diagonal s*Rᵀ) i j)^2 = ∑ i, (s i)^2 := by
  let D := diagonal s
  let T := L*D*Rᵀ
  change ∑ i, ∑ j, (T i j)^2 = _
  rw [← trace_gram_frobenius]
  have hgram : Tᵀ*T=R*(D*D)*Rᵀ := by
    calc
      Tᵀ*T = (R * D * Lᵀ) * (L * D * Rᵀ) := by simp [T,D,Matrix.transpose_mul,Matrix.mul_assoc]
      _ = R*(D*(Lᵀ*L)*D)*Rᵀ := by simp only [Matrix.mul_assoc]
      _ = _ := by rw [hL,Matrix.mul_one]
  rw [hgram,trace_mul_cycle,hR,Matrix.one_mul,Matrix.diagonal_mul_diagonal,trace_diagonal]
  simp [pow_two]

/-- A diagonal of singular values minimizes the variance floor among its
two-sided orthogonal representatives. -/
theorem orthogonal_variance_floor (L R : Matrix n n ℝ) (hL : Lᵀ*L=1) (hR : Rᵀ*R=1)
    (s : n → ℝ) :
    ∑ i, (s i - (s i)^2) ≤ entrywiseVarianceFloor (L*diagonal s*Rᵀ) := by
  let D := diagonal s
  let T := L*D*Rᵀ
  let O := R*Lᵀ
  have hO : O*Oᵀ=1 := by
    have hL' : (Lᵀ)ᵀ*Lᵀ=1 := by rw [transpose_transpose]; exact mul_eq_one_comm.mp hL
    exact mul_eq_one_comm.mp (orthogonal_mul hR hL')
  have hscale : UnitEntries O := orthogonal_entries O hO
  have htrace : trace (O*T) = ∑ i, s i := by
    have ho : O*T=R*D*Rᵀ := by
      calc
        _ = R*((Lᵀ*L)*D)*Rᵀ := by simp only [O,T,Matrix.mul_assoc]
        _ = _ := by rw [hL,Matrix.one_mul]
    rw [ho, trace_mul_cycle, hR, Matrix.one_mul, trace_diagonal]
  have hsum : trace (O*T) ≤ ∑ i, ∑ j, |T i j| := by
    simp only [trace, diag_apply, Matrix.mul_apply]
    rw [Finset.sum_comm]
    refine Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ ?_
    calc
      _ ≤ |O j i * T i j| := le_abs_self _
      _ = |O j i| * |T i j| := abs_mul _ _
      _ ≤ _ := by simpa using mul_le_mul_of_nonneg_right (hscale j i) (abs_nonneg (T i j))
  have hsq : ∑ i, ∑ j, (T i j)^2 = ∑ i, (s i)^2 := orthogonal_frobenius_sq L R hL hR s
  rw [htrace] at hsum
  change _ ≤ entrywiseVarianceFloor T
  simp only [entrywiseVarianceFloor, Finset.sum_sub_distrib]
  rw [hsq]
  exact sub_le_sub_right hsum _

theorem diagonal_variance_floor (s : n → ℝ) (hs : ∀ i, 0 ≤ s i) :
    entrywiseVarianceFloor (diagonal s) = ∑ i, (s i - (s i)^2) := by
  unfold entrywiseVarianceFloor
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_eq_single i]
  · simp [abs_of_nonneg (hs i)]
  · intro j _ hji
    simp [Matrix.diagonal_apply_ne s (Ne.symm hji)]
  · simp

end GaugeFloors.Stochastic
