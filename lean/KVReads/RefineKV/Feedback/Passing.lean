module

public import KVReads.RefineKV.Feedback.Passing.Necessity
public import KVReads.RefineKV.Feedback.Passing.Ranking
import Mathlib.Tactic

/-! Exactly which shared sets pass the certificate in the four-cache construction. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

theorem light_passes {c : Coefficients} (hc : CoefficientBounds c)
    {w : Fin 4} {h : Fin 6} (hl : blockOf h = w) {S : Finset PageId} (hs : enough w S) :
    ((table c w h).totals S).bound < 1 / 20 := by
  -- It suffices to open A and exactly 57 of the target pages in S.
  obtain ⟨R, hR, h57⟩ := Finset.exists_subset_card_eq hs.2
  have hsub : common ∪ R ⊆ S := Finset.union_subset hs.1 (hR.trans Finset.inter_subset_left)
  have htarget : (common ∪ R) ∩ target w = R := by
    rw [Finset.union_inter_distrib_right,
      Finset.disjoint_iff_inter_eq_empty.mp (disjoint_common_target w), Finset.empty_union,
      Finset.inter_eq_left.mpr (hR.trans Finset.inter_subset_right)]
  refine (PageTable.bound_antitone (table_valid hc w h) hsub).trans_lt ?_
  rw [totals_of_common_subset c w h Finset.subset_union_left, ite_eq_left hl, hl, htarget, h57]
  exact light_at_57 hc

theorem heavy_passes {c : Coefficients} (hc : CoefficientBounds c)
    {w : Fin 4} {h : Fin 6} (hh : blockOf h ≠ w) {S : Finset PageId} (hA : common ⊆ S) :
    ((table c w h).totals S).bound < 1 / 20 := by
  refine (PageTable.bound_antitone (table_valid hc w h) hA).trans_lt ?_
  simpa [totals_common, hh, afterCommon] using heavy_at_0 hc

/-- Every shared set passes on all six heads precisely when it contains A and
at least 57 pages of the target block. -/
theorem passes_iff (c : Fin 6 → Coefficients) (hc : ∀ h, CoefficientBounds (c h))
    (w : Fin 4) (S : Finset PageId) :
    (∀ h, ((table (c h) w h).totals S).bound ≤ 1 / 20) ↔ enough w S := by
  constructor
  · intro hp
    obtain ⟨h, hl⟩ := exists_light w
    exact enough_of_light_pass (hc h) hl (hp h)
  · intro hs h
    by_cases hl : blockOf h = w
    · exact (light_passes (hc h) hl hs).le
    · exact (heavy_passes (hc h) hl hs.1).le

end KVReads.RefineKV.Feedback
