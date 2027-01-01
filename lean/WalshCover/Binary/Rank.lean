module

public import Mathlib.LinearAlgebra.Matrix.Hadamard
public import Mathlib.LinearAlgebra.Matrix.Rank

/-! Rank bounds from row spaces, with pointwise multiplication of rows. -/

@[expose] public section
namespace WalshCover.Binary

open Matrix Module Submodule
open scoped Pointwise

variable {K : Type*} [Field K]

/-- Products of pairs of basis vectors span the product of two subspaces. -/
private theorem finrank_mul_le {V : Type*} [Ring V] [Algebra K V] [FiniteDimensional K V]
    (S T : Submodule K V) : finrank K (S * T : Submodule K V) ≤ finrank K S * finrank K T := by
  let v (P : Submodule K V) := P.subtype ∘ finBasis K P
  have spans (P : Submodule K V) : span K (Set.range (v P)) = P := by
    unfold v
    rw [Set.range_comp, span_image, Basis.span_eq, map_subtype_top]
  have pairs : Set.range (v S) * Set.range (v T) =
      Set.range (fun i : _ × _ => v S i.1 * v T i.2) :=
    Set.image2_range (· * ·) (v S) (v T)
  conv_lhs => rw [← spans S, ← spans T, span_mul_span, pairs]
  exact (finrank_range_le_card _).trans (by simp)

variable {m n : Type*} [Finite m] [Fintype n]

/-- Any space containing all rows bounds the matrix rank by its dimension. -/
theorem rank_le_of_rows (A : Matrix m n K) (S : Submodule K (n → K))
    (h : ∀ i, A.row i ∈ S) : A.rank ≤ finrank K S := by
  rw [rank_eq_finrank_span_row]
  exact finrank_mono (span_le.mpr (Set.range_subset_iff.mpr h))

/-- The rows of a sum lie in the sum of the row spaces. -/
theorem rank_add_le (A B : Matrix m n K) : (A + B).rank ≤ A.rank + B.rank := by
  rw [A.rank_eq_finrank_span_row, B.rank_eq_finrank_span_row]
  refine (rank_le_of_rows _ _ ?_).trans (finrank_add_le_finrank_add_finrank _ _)
  exact fun i => add_mem_sup (subset_span (Set.mem_range_self i))
    (subset_span (Set.mem_range_self i))

/-- The rank of an entrywise product is at most the product of the ranks. -/
theorem rank_hadamard_le (A B : Matrix m n K) : (A ⊙ B).rank ≤ A.rank * B.rank := by
  rw [A.rank_eq_finrank_span_row, B.rank_eq_finrank_span_row]
  refine (rank_le_of_rows _ _ ?_).trans (finrank_mul_le _ _)
  exact fun i => mul_mem_mul (subset_span (Set.mem_range_self i))
    (subset_span (Set.mem_range_self i))

end WalshCover.Binary
