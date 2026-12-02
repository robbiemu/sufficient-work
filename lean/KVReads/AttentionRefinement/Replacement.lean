module

public import Mathlib.Analysis.Normed.Group.Basic
public import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Tactic.Abel

/-! Replacing one summand in an exact cache of per-page quantities. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement

/-- The cache equals the exact sum of the stored entries. This identity applies to
scalar caps, masses, vectors or matrices. -/
theorem replacePage_eq_recompute {P A : Type*} [Fintype P] [DecidableEq P] [AddCommGroup A]
    (stored : P → A) (page : P) (new : A) :
    ∑ c, Function.update stored page new c = (∑ c, stored c) - stored page + new := by
  rw [Finset.sum_update_of_mem (Finset.mem_univ page)]
  rw [Finset.sum_eq_add_sum_sdiff_singleton_of_mem (Finset.mem_univ page) stored]
  abel

/-- To reuse an old cap after a single page update, the other caps must still bound
their current contributions. A change of candidate requires these hypotheses anew for
any contribution that depends on the candidate. -/
theorem replacePage_bound {P E : Type*} [Fintype P] [DecidableEq P] [NormedAddCommGroup E]
    (stored : P → ℝ) (page : P) (new : ℝ) (contribution : P → E)
    (hpage : ‖contribution page‖ ≤ new)
    (hrest : ∀ c, c ≠ page → ‖contribution c‖ ≤ stored c) :
    ‖∑ c, contribution c‖ ≤ (∑ c, stored c) - stored page + new := by
  rw [← replacePage_eq_recompute]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun c _ ↦ ?_)
  by_cases h : c = page
  · subst c
    simpa using hpage
  · simpa [Function.update_of_ne h] using hrest c h

end KVReads.AttentionRefinement
