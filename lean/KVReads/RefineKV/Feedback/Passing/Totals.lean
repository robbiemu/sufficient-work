module

public import KVReads.RefineKV.Feedback.Passing.Table
import Mathlib.Tactic

/-! Reducing the certificate on a shared set to counts in a single head's block. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

theorem blockValue_eq (j : Fin 4) (a b : ℝ) (p : PageId) :
    blockValue j a b p = (if p ∈ common then a else 0) + (if p ∈ target j then b else 0) := by
  rcases p with i | ⟨k, i⟩ <;> simp [blockValue]

private theorem sum_blockValue (j : Fin 4) (a b : ℝ) (S : Finset PageId) :
    ∑ p ∈ S, blockValue j a b p = (S ∩ common).card * a + (S ∩ target j).card * b := by
  simp_rw [blockValue_eq]
  rw [Finset.sum_add_distrib, Finset.sum_ite_mem, Finset.sum_ite_mem]
  simp

/-- With A open, only the count of opened pages in the head's B block matters. -/
noncomputable def afterCommon (c : Coefficients) (z k : ℝ) : Totals ℝ :=
  ⟨z + k * c.n, (64 - k) * c.n, (64 - k) * c.b⟩

theorem totals_of_common_subset (c : Coefficients) (w : Fin 4) (h : Fin 6)
    {S : Finset PageId} (hS : common ⊆ S) :
    (table c w h).totals S = afterCommon c (if blockOf h = w then c.L else c.U)
      (S ∩ target (blockOf h)).card := by
  unfold PageTable.totals
  simp only [table_initialMass, table_gain, Finset.sum_sdiff_eq_sub (Finset.subset_univ S)]
  simp only [table, sum_blockValue, Finset.inter_eq_right.mpr hS, Finset.univ_inter,
    card_common, card_target, Nat.cast_ofNat, afterCommon]
  congr 1
  · split <;> simp only [Coefficients.L, Coefficients.U] <;> ring
  · ring
  · ring

theorem totals_common (c : Coefficients) (w : Fin 4) (h : Fin 6) :
    (table c w h).totals common =
      ⟨if blockOf h = w then c.L else c.U, 64 * c.n, 64 * c.b⟩ := by
  rw [totals_of_common_subset c w h Finset.Subset.rfl,
    Finset.disjoint_iff_inter_eq_empty.mp (disjoint_common_target _)]
  simp [afterCommon]

end KVReads.RefineKV.Feedback
