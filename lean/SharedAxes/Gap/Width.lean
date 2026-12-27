module

public import SharedAxes.Gap.Operator
public import SharedAxes.Gap.Single
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The spectral width is taken over the whole output space. Every rotated Gram
and its diagonal have the same midpoint bound, even when the product loses rank. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

theorem col_unit (P : Axes m) (i : Fin m) : len (P.val.col i) = 1 := by
  rw [len,axis_unit,Real.sqrt_one]

theorem op_diag {r : ℝ} (hr : 0 ≤ r) {d : Fin m → ℝ} (hd : ∀ i, |d i| ≤ r) :
    op (diagonal d) ≤ r := by
  refine (op_le hr _).mpr fun x ↦ ?_
  apply le_of_sq_le_sq _ (mul_nonneg hr (len_nn _))
  rw [mul_pow,len_sq,len_sq,energy,energy,Finset.mul_sum]
  apply sum_le_sum
  intro i _
  rw [mulVec_diagonal,mul_pow,← sq_abs (d i)]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) (hd i) 2) (sq_nonneg _)

theorem op_entry (C : Matrix (Fin m) (Fin n) ℝ) (i : Fin m) (j : Fin n) :
    |C i j| ≤ op C := by
  refine le_trans ?_ (op_column C j)
  apply le_of_sq_le_sq _ (len_nn _)
  rw [len_sq,sq_abs]
  exact single_le_sum (f := fun t ↦ (C t j)^2) (fun t _ ↦ sq_nonneg _) (mem_univ _)

theorem gram_diagonal (C : Matrix (Fin m) (Fin n) ℝ) :
    ∃ P : Axes m, inBasis P (gram C) = diagonal (gram_hermitian C).eigenvalues := by
  let h := gram_hermitian C
  refine ⟨basisAxes h.eigenvectorBasis, inBasis_of_eigenvectors _ _ _ ?_⟩
  intro i
  exact congrArg (WithLp.toLp 2) (h.mulVec_eigenvectorBasis i)

theorem gram_slot (C : Matrix (Fin m) (Fin n) ℝ) (i : Fin m) :
    0 ≤ (gram_hermitian C).eigenvalues i ∧ (gram_hermitian C).eigenvalues i ≤ op C ^ 2 := by
  obtain ⟨P,hP⟩ := gram_diagonal C
  let T := inAxes P C 1
  have ht : gram T = diagonal (gram_hermitian C).eigenvalues :=
    (gram_inAxes _ _ _).trans hP
  have h : (gram_hermitian C).eigenvalues i = len ((Tᵀ).col i)^2 := by
    rw [← diagonal_apply_eq (gram_hermitian C).eigenvalues i,← ht,len_sq,← dot_energy]
    rfl
  rw [h]
  have hs : op Tᵀ = op C := (op_transpose T).trans (op_inAxes P C 1)
  exact ⟨sq_nonneg _,pow_le_pow_left₀ (len_nn _) ((op_column Tᵀ i).trans_eq hs) 2⟩

variable [NeZero m]

def least (C : Matrix (Fin m) (Fin n) ℝ) :=
  univ.inf' univ_nonempty (gram_hermitian C).eigenvalues

def width (C : Matrix (Fin m) (Fin n) ℝ) := op C ^ 2 - least C

def midpoint (C : Matrix (Fin m) (Fin n) ℝ) := (op C ^ 2 + least C) / 2

theorem least_le (C : Matrix (Fin m) (Fin n) ℝ) (i : Fin m) :
    least C ≤ (gram_hermitian C).eigenvalues i :=
  inf'_le _ (mem_univ _)

theorem least_nn (C : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ least C :=
  le_inf' _ _ fun i _ ↦ (gram_slot C i).1

theorem width_nn (C : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ width C :=
  sub_nonneg.mpr ((least_le C 0).trans (gram_slot C 0).2)

omit [NeZero m] in
theorem centered_inBasis (P : Axes m) (H : Matrix (Fin m) (Fin m) ℝ) (c : ℝ) :
    inBasis P (H - c • (1 : Matrix (Fin m) (Fin m) ℝ)) =
      inBasis P H - c • (1 : Matrix (Fin m) (Fin m) ℝ) := by
  simp only [inBasis, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul,Matrix.smul_mul,
    Matrix.mul_one,axes_transpose_mul]

theorem centered_gram (C : Matrix (Fin m) (Fin n) ℝ) :
    op (gram C - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ)) ≤ width C / 2 := by
  obtain ⟨P,hP⟩ := gram_diagonal C
  rw [← op_inAxes P _ P]
  change op (inBasis P _) ≤ _
  rw [centered_inBasis,hP]
  have diagEq : diagonal (gram_hermitian C).eigenvalues - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ) =
      diagonal (fun i ↦ (gram_hermitian C).eigenvalues i - midpoint C) := by
    ext i j
    by_cases h : i = j <;> simp [h]
  rw [diagEq]
  refine op_diag (div_nonneg (width_nn C) (by norm_num)) fun i ↦ ?_
  rw [abs_le]
  unfold width midpoint
  constructor <;> linarith [(gram_slot C i).2,least_le C i]

theorem centered_rotated (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) :
    op (inBasis P (gram C) - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ)) ≤ width C / 2 := by
  rw [← centered_inBasis]
  exact (op_inAxes P _ P).trans_le (centered_gram C)

theorem centered_diag (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) :
    op (diagonal (diag (inBasis P (gram C))) - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ))
      ≤ width C / 2 := by
  let J := inBasis P (gram C) - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ)
  have eq : diagonal (diag (inBasis P (gram C))) - midpoint C • (1 : Matrix (Fin m) (Fin m) ℝ) =
      diagonal (diag J) := by
    ext i j
    by_cases h : i = j <;> simp [J,h]
  rw [eq]
  refine op_diag (div_nonneg (width_nn C) (by norm_num)) fun i ↦ ?_
  exact (op_entry J i i).trans (centered_rotated P C)

end SharedAxes.Gap
