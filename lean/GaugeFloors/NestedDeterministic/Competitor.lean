module

public import GaugeFloors.NestedDeterministic.Decomposition
public import FixedGridQuantization.Channels
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Compare the maximum symbol with the realizable rank-one ternary product obtained by
lowering its first column by one. Its exact singular spectrum supplies the leading-value
bound at every spectral tie. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Matrix FixedGridQuantization Real
open scoped BigOperators

variable {n N : ℕ}

/-- The columns of this symbol are all constant, so it has rank at most one. -/
noncomputable def slab (v : Fin (n+1) → ℝ) : Matrix (Fin (n+1)) (Fin (n+1)) ℝ :=
  vecMulVec (fun _ ↦ 1) v

theorem slab_tail (v : Fin (n+1) → ℝ) (j : Fin n) : matrixSingularValue (slab v) j.succ = 0 := by
  apply (Matrix.toEuclideanLin (slab v)).singularValues_eq_zero_iff_le_finrank_range.mpr
  have hr : Module.finrank ℝ (Matrix.toEuclideanLin (slab v)).range ≤ 1 := by
    rw [Matrix.toEuclideanLin_eq_toLin_orthonormal, ← Matrix.rank_eq_finrank_range_toLin]
    exact rank_vecMulVec_le _ _
  exact hr.trans (Nat.succ_le_succ (Nat.zero_le _))

theorem slab_major (v : Fin (n+1) → ℝ) : matrixSingularValue (slab v) 0 = √(frobeniusSquare (slab v)) := by
  rw [frobenius_singular, Fin.sum_univ_succ]
  simp only [slab_tail, zero_pow (by decide : 2 ≠ 0), Finset.sum_const_zero, add_zero, Fin.val_zero,
    Real.sqrt_sq (matrixSingularValue_nonneg _ _)]

noncomputable def lowered (n : ℕ) : Matrix (Fin (n+1)) (Fin (n+1)) ℝ :=
  slab (fun j ↦ if j = 0 then (n : ℝ) else (n+1 : ℝ))

theorem lowered_product (n : ℕ) : ProductAlphabet (k := Fin (n+1)) (lowered n) := by
  let U : Matrix (Fin (n+1)) (Fin (n+1)) ℝ := Matrix.of fun _ _ ↦ 1
  let V : Matrix (Fin (n+1)) (Fin (n+1)) ℝ := Matrix.of fun i j ↦ if i = 0 ∧ j = 0 then 0 else 1
  refine ⟨U, V, fun _ _ ↦ Or.inr (Or.inr rfl), ?_, ?_⟩
  · intro i j
    by_cases h : i = 0 ∧ j = 0 <;> simp [V, h]
  · ext i j
    by_cases hj : j = 0 <;> simp [U, V, hj, Matrix.mul_apply, Fin.sum_univ_succ,
      lowered, slab, Matrix.vecMulVec]

noncomputable def loweredRadius (n : ℕ) : ℝ := √((n+1 : ℝ)^4 - 2*(n+1 : ℝ)^2 + (n+1 : ℝ))

theorem lowered_major (n : ℕ) : matrixSingularValue (lowered n) 0 = loweredRadius n := by
  rw [lowered, slab_major, loweredRadius]
  congr 1
  simp [frobeniusSquare, slab, Matrix.vecMulVec, Fin.sum_univ_succ]
  ring

theorem max_as_slab (n : ℕ) : allMaximum (Fin (n+1)) = slab (fun _ ↦ (n+1 : ℝ)) := by
  ext i j
  simp [allMaximum, slab, Matrix.vecMulVec]

theorem maximum_major (n : ℕ) : matrixSingularValue (allMaximum (Fin (n+1))) 0 = (n+1 : ℝ)^2 := by
  rw [max_as_slab, slab_major]
  have h : frobeniusSquare (slab fun _ : Fin (n+1) ↦ (n+1 : ℝ)) = ((n+1 : ℝ)^2)^2 := by
    simp [frobeniusSquare, slab, Matrix.vecMulVec]
    ring
  rw [h, Real.sqrt_sq (sq_nonneg _)]

noncomputable def spectralDistance (K Z : Matrix (Fin N) (Fin N) ℝ) : ℝ :=
  ∑ i : Fin N, (matrixSingularValue K i - matrixSingularValue Z i)^2

def NearestMaximum (K : Matrix (Fin N) (Fin N) ℝ) : Prop :=
  ∀ Z, ProductAlphabet (k := Fin N) Z → spectralDistance K (allMaximum (Fin N)) ≤ spectralDistance K Z

theorem nearest_midpoint [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (h : NearestMaximum K) :
    (n+1 : ℝ)^2 + loweredRadius n ≤ 2 * matrixSingularValue K 0 := by
  have hc := h _ (lowered_product n)
  simp only [spectralDistance, Fin.sum_univ_succ, Fin.val_zero] at hc
  rw [maximum_major, lowered_major] at hc
  simp only [max_as_slab, lowered, slab_tail, sub_zero, add_le_add_iff_right] at hc
  have hdim : 1 ≤ (n : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
  have hrad : loweredRadius n < (n+1 : ℝ)^2 := by
    unfold loweredRadius
    apply (Real.sqrt_lt' (by positivity)).mpr
    nlinarith [sq_nonneg (n : ℝ)]
  by_contra! hlt
  have hh := mul_pos (sub_pos.mpr hrad) (sub_pos.mpr hlt)
  linarith only [hc, hh]

end GaugeFloors.NestedDeterministic
