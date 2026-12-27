module

public import SharedAxes.Gap.Length
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A diagonalization of the off-diagonal part of one outer product has at most
one positive slot, and its trace is zero. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

def off (H : Matrix (Fin m) (Fin m) ℝ) := H - diagonal (diag H)

def cross (x : Fin m → ℝ) := off (vecMulVec x x)

private theorem cross_hermitian (x : Fin m → ℝ) : (cross x).IsHermitian := by
  rw [isHermitian_iff_isSymm]
  change (cross x)ᵀ = cross x
  simp [cross,off]

private theorem column_dot (P : Axes m) (i j : Fin m) :
    P.val.col i ⬝ᵥ P.val.col j = (1 : Matrix (Fin m) (Fin m) ℝ) i j :=
  congrFun (congrFun (axes_transpose_mul P) i) j

theorem axis_unit (P : Axes m) (i : Fin m) : energy (P.val.col i) = 1 := by
  rw [← dot_energy,column_dot,one_apply_eq]

private theorem coordinates (x : Fin m → ℝ) (P : Axes m) (i j : Fin m) :
    inBasis P (cross x) i j = (x ⬝ᵥ P.val.col i) * (x ⬝ᵥ P.val.col j) -
      rowscale x (P.val.col i) ⬝ᵥ rowscale x (P.val.col j) := by
  unfold cross off inBasis
  rw [Matrix.mul_sub,Matrix.sub_mul,Matrix.sub_apply]
  congr 1
  · simp only [Matrix.mul_apply,vecMulVec_apply,transpose_apply,col_apply,dotProduct]
    rw [Finset.sum_mul_sum,sum_comm]
    refine sum_congr rfl fun s _ ↦ ?_
    rw [Finset.sum_mul]
    exact sum_congr rfl fun t _ ↦ by ring
  · rw [Matrix.mul_apply]
    simp only [mul_diagonal,diag_apply,vecMulVec_apply,
      transpose_apply,col_apply,dotProduct,rowscale]
    exact sum_congr rfl fun _ _ ↦ by ring

theorem cross_eigenvalues (x : Fin m → ℝ) :
    ∃ (P : Axes m) (d : Fin m → ℝ), inBasis P (cross x) = diagonal d ∧
      ∑ i, d i = 0 ∧ nuclearNorm (cross x) = ∑ i, |d i| := by
  obtain ⟨P,diagP,_⟩ := exists_common_diagonal (cross_hermitian x) (cross_hermitian x) (Commute.refl _)
  let d := diag (inBasis P (cross x))
  have he : inBasis P (cross x) = diagonal d := diagP.diagonal_diag.symm
  refine ⟨P,d,he,?_,?_⟩
  · rw [← trace_diagonal, ← he, inBasis, trace_mul_cycle, axes_mul_transpose, Matrix.one_mul]
    simp [cross,off,trace,vecMulVec_apply]
  · rw [← nuclear_inAxes P _ P]
    change nuclearNorm (inBasis P (cross x)) = _
    rw [he,nuclear_diagonal]

variable {x : Fin m → ℝ} {P : Axes m} {d : Fin m → ℝ}

theorem diagonal_slot (hd : inBasis P (cross x) = diagonal d) (i : Fin m) :
    d i = (x ⬝ᵥ P.val.col i)^2 - energy (rowscale x (P.val.col i)) := by
  have h := coordinates x P i i
  rwa [hd,diagonal_apply_eq,← sq,dot_energy] at h

/-- If two slots were positive, their off-diagonal entry could not vanish:
the omitted diagonal contributes a positive semidefinite Gram matrix. -/
theorem one_positive (hd : inBasis P (cross x) = diagonal d) {i j : Fin m}
    (hi : 0 < d i) (hj : 0 < d j) : i = j := by
  by_contra ne
  have hz := coordinates x P i j
  rw [hd,diagonal_apply_ne _ ne,eq_comm,sub_eq_zero] at hz
  rw [diagonal_slot hd i, sub_pos] at hi
  rw [diagonal_slot hd j, sub_pos] at hj
  have h := sum_mul_sq_le_sq_mul_sq univ (rowscale x (P.val.col i)) (rowscale x (P.val.col j))
  change (_ ⬝ᵥ _)^2 ≤ energy _ * energy _ at h
  rw [← hz,mul_pow] at h
  exact ((mul_le_mul_of_nonneg_right hi.le (energy_nn _)).trans_lt
    (mul_lt_mul_of_pos_left hj ((energy_nn _).trans_lt hi))).not_ge h

end SharedAxes.Gap
