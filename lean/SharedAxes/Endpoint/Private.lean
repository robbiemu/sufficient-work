module

public import SharedAxes.Endpoint.Blocks
public import SharedAxes.Floors
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Lower bound at the second floor. Equality forces one private basis to serve
every block of the first product. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

variable (C : Matrix (Fin m) (Fin k) ℝ) (D : Matrix (Fin m) (Fin n) ℝ)

def privateGram (j : Block D) := Cᵀ * proj D j * C

def Compatible := ∀ i j : Block D, Commute (privateGram C D i) (privateGram C D j)

def blockSum := ∑ j : Block D, nuclearNorm (proj D j * C)

def lower := blockSum C D - pairing C C

def blockEntries (P : Axes m) (Q : Axes k) :=
  ∑ j : Block D, entrySum (inAxes P (proj D j * C) Q)

theorem private_gram (j : Block D) :
    privateGram C D j = gram ((proj D j * C)ᵀ) := by
  simp only [privateGram,gram,transpose_mul,transpose_transpose,proj_symm,
    Matrix.mul_assoc,← Matrix.mul_assoc (proj D j) (proj D j),proj_sq]

theorem private_in_axes (P : Axes m) (Q : Axes k) (j : Block D) :
    inBasis Q (privateGram C D j) = gram (inAxes P (proj D j * C) Q)ᵀ := by
  rw [private_gram,← gram_inAxes Q _ P]
  simp only [inAxes,transpose_mul,transpose_transpose,Matrix.mul_assoc]

theorem split_entries (P : Axes m) (Q : Axes k) (hd : (inBasis P (gram D)).IsDiag) :
    entrySum (inAxes P C Q) = blockEntries C D P Q := by
  have counts (i : Fin m) : ∑ j : Block D, (if inBasis P (gram D) i i = j.val then (1:ℝ) else 0) = 1 := by
    have h := congrArg (fun M ↦ inBasis P M i i) (proj_sum D)
    simp only [matrix_sum, matrix_one,Matrix.sum_apply,coordinate_cut P hd,cut,
      diagonal_apply_eq,diag_apply,one_apply_eq] at h
    exact h
  unfold blockEntries entrySum
  rw [sum_comm (s := (univ : Finset (Block D)))]
  refine sum_congr rfl fun i _ ↦ ?_
  rw [sum_comm]
  refine sum_congr rfl fun a _ ↦ ?_
  calc
    _ = (∑ j : Block D, if inBasis P (gram D) i i = j.val then (1:ℝ) else 0) *
        |inAxes P C Q i a| := by rw [counts,one_mul]
    _ = _ := by
      rw [Finset.sum_mul]
      exact sum_congr rfl fun j _ ↦ by rw [projected_rows P C Q hd]; split <;> simp

theorem block_bound (P : Axes m) (Q : Axes k) : blockSum C D ≤ blockEntries C D P Q :=
  sum_le_sum fun _ _ ↦ nuclear_le_entrySum_inAxes _ _ _

theorem block_eq_iff (P : Axes m) (Q : Axes k) :
    blockEntries C D P Q = blockSum C D ↔
      ∀ j : Block D, PartialMatching (inAxes P (proj D j * C) Q) := by
  rw [eq_comm,blockEntries,blockSum,
    sum_eq_sum_iff_of_le (fun _ _ ↦ nuclear_le_entrySum_inAxes _ _ _)]
  simp only [mem_univ,forall_const,eq_comm (a := nuclearNorm _),entrySum_eq_nuclear_iff]

theorem necessary (P : Axes m) (Q : Axes k) (he : blockEntries C D P Q = blockSum C D) :
    Compatible C D := by
  have hd (j : Block D) : (inBasis Q (privateGram C D j)).IsDiag := by
    rw [private_in_axes C D P]
    exact ((block_eq_iff C D P Q).mp he j).transpose.gram_isDiag
  exact fun i j ↦ commute_of_common_diagonal Q (hd i) (hd j)

end SharedAxes.Endpoint
