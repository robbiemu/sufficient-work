module

public import WalshCover.Minor.Entries
public import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.Combinatorics.Colex

/-!
# Subset factorization of a leading Walsh minor

Every subset of the one-bits of an index below `n` is itself encoded by an index below `n`.
This both makes the subset matrix unit lower triangular and lets its columns enumerate
the terms of the expansion of each Walsh entry.
-/

@[expose] public section

open scoped Matrix

namespace WalshCover

private theorem sum_le_of_subset {s : Finset ℕ} {x : ℕ} (h : s ⊆ oneBits x) :
    (∑ i ∈ s, 2 ^ i) ≤ x := by
  simpa [oneBits] using Finset.sum_le_sum_of_subset (f := fun i => (2 : ℕ) ^ i) h

/-- The zeta matrix for inclusion of sets of one-bits in binary order. -/
noncomputable def subsetZeta (n : ℕ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun x u => if oneBits u.val ⊆ oneBits x.val then 1 else 0

theorem subsetZeta_det (n : ℕ) : (subsetZeta n).det = 1 := by
  have h : (subsetZeta n).IsLowerTriangular := by
    intro x u hxu
    change x.val < u.val at hxu
    exact ite_eq_right fun hsub => hxu.not_ge (by simpa [oneBits] using sum_le_of_subset hsub)
  rw [Matrix.det_of_isLowerTriangular _ h]
  simp [subsetZeta]

/-- Enumerate subsets exactly once using the labels below `n`. -/
private theorem sum_powerset_eq {n : ℕ} (x : Fin n) {s : Finset ℕ} (hs : s ⊆ oneBits x.val)
    (f : Finset ℕ → ℝ) :
    ∑ u ∈ s.powerset, f u =
      ∑ i : Fin n, if oneBits i.val ⊆ s then f (oneBits i.val) else 0 := by
  rw [← Finset.sum_filter]
  symm
  refine Finset.sum_bij (fun i _ => oneBits i.val) ?_ ?_ ?_ (fun _ _ => rfl)
  · exact fun _ hi => Finset.mem_powerset.mpr (Finset.mem_filter.mp hi).2
  · exact fun _ _ _ _ h => Fin.ext (Finset.equivBitIndices.injective h)
  · intro u hu
    have h := Finset.mem_powerset.mp hu
    let i : Fin n := ⟨∑ j ∈ u, 2 ^ j, (sum_le_of_subset (h.trans hs)).trans_lt x.isLt⟩
    have hi : oneBits i.val = u := Finset.toFinset_bitIndices_sum_two_pow u
    exact ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi.symm ▸ h⟩, hi⟩

private theorem sign_eq_sum (s : Finset ℕ) :
    (-1 : ℝ) ^ s.card = ∑ u ∈ s.powerset, (-2 : ℝ) ^ u.card := by
  have h : (1 : ℝ) + -2 = -1 := by norm_num
  simpa [h] using Finset.prod_one_add (f := fun _ : ℕ => (-2 : ℝ)) s

/-- Expanding `(1 - 2) ^ |x ∩ y|` gives the product through the common subsets. -/
theorem minor_factorization (n : ℕ) :
    minor n = subsetZeta n * Matrix.diagonal (fun u : Fin n => (-2 : ℝ) ^ (oneBits u.val).card)
      * (subsetZeta n)ᵀ := by
  ext y x
  rw [minor, Matrix.of_apply, sign_eq_sum, sum_powerset_eq x Finset.inter_subset_left,
    Matrix.mul_apply]
  refine Finset.sum_congr rfl fun u _ => ?_
  rw [Matrix.mul_diagonal, Matrix.transpose_apply]
  simp only [subsetZeta, Matrix.of_apply, Finset.subset_inter_iff, ite_and, mul_ite, ite_mul,
    mul_one, one_mul, mul_zero, zero_mul]

end WalshCover
