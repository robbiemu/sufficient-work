module

public import SharedAxes.Gap.Width
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! One projector for every distinct output eigenvalue, including zero if present.
The identities below characterize its action without fixing a basis within a block. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

theorem matrix_sum {ι : Type*} (s : Finset ι) (P : Axes m)
    (f : ι → Matrix (Fin m) (Fin m) ℝ) :
    inBasis P (∑ i ∈ s, f i) = ∑ i ∈ s, inBasis P (f i) := by
  simp only [inBasis,Matrix.mul_sum, Matrix.sum_mul]

theorem matrix_scale (P : Axes m) (c : ℝ) (H : Matrix (Fin m) (Fin m) ℝ) :
    inBasis P (c • H) = c • inBasis P H := by
  simp only [inBasis,Matrix.mul_smul,Matrix.smul_mul]

theorem matrix_one (P : Axes m) : inBasis P 1 = 1 := by
  rw [inBasis,Matrix.mul_one,axes_transpose_mul]

theorem matrix_zero (P : Axes m) : inBasis P 0 = 0 := by simp [inBasis]

def cut (d : Fin m → ℝ) (r : ℝ) :=
  diagonal (fun i ↦ if d i = r then (1:ℝ) else 0)

variable (D : Matrix (Fin m) (Fin n) ℝ)

/-- A subtype of distinct eigenvalues. Empty for the zero-dimensional space. -/
abbrev Block := ↥(univ.image (gram_hermitian D).eigenvalues)

def atIndex (i : Fin m) : Block D :=
  ⟨(gram_hermitian D).eigenvalues i,mem_image_of_mem _ (mem_univ _)⟩

def origin : Axes m := (Gap.gram_diagonal D).choose

theorem diagonalized :
    inBasis (origin D) (gram D) = diagonal (gram_hermitian D).eigenvalues :=
  (Gap.gram_diagonal D).choose_spec

def proj (j : Block D) :=
  fromAxes (origin D) (cut (gram_hermitian D).eigenvalues j.val) (origin D)

theorem at_origin (j : Block D) :
    inBasis (origin D) (proj D j) = cut (gram_hermitian D).eigenvalues j.val :=
  inAxes_fromAxes _ _ _

theorem proj_symm (j : Block D) : (proj D j)ᵀ = proj D j := by
  simp only [proj,fromAxes,transpose_mul,transpose_transpose,cut,diagonal_transpose,Matrix.mul_assoc]

theorem proj_sq (j : Block D) : proj D j * proj D j = proj D j := by
  apply inBasis_injective (origin D)
  rw [inBasis_mul,at_origin,cut,diagonal_mul_diagonal]
  exact congrArg diagonal (by ext i; split <;> simp)

theorem proj_disjoint {i j : Block D} (h : i ≠ j) : proj D i * proj D j = 0 := by
  apply inBasis_injective (origin D)
  rw [inBasis_mul,at_origin,at_origin,cut,cut,diagonal_mul_diagonal,matrix_zero]
  have ne : i.val ≠ j.val := fun he ↦ h (Subtype.ext he)
  ext a b
  by_cases eq : a = b <;> simp [eq]
  grind

theorem proj_eigen (j : Block D) : gram D * proj D j = j.val • proj D j := by
  apply inBasis_injective (origin D)
  rw [inBasis_mul,matrix_scale,at_origin,diagonalized,cut,diagonal_mul_diagonal]
  ext a b
  by_cases eq : a = b <;> simp [eq]
  split <;> simp_all

theorem proj_sum : ∑ j, proj D j = 1 := by
  apply inBasis_injective (origin D)
  rw [matrix_sum,matrix_one]
  ext i k
  rw [Matrix.sum_apply]
  simp only [at_origin,cut]
  by_cases eq : i = k
  · subst k
    have h (j : Block D) : (gram_hermitian D).eigenvalues i = j.val ↔ atIndex D i = j :=
      ⟨fun e ↦ Subtype.ext e, fun e ↦ congrArg Subtype.val e⟩
    simp [h]
  · simp [eq]

end SharedAxes.Endpoint
