module

public import KVReads.RefineKV.Feedback.Selection.Cost

/-! Section 7 of the mixed-state re-scoring draft. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Selection

variable {Head Page : Type*} [Fintype Head] [Nonempty Head] [DecidableEq Page]
    {x : Head → Page → Plane} (I : Index x)

/-- Initialize from distinct page IDs. Each nonempty round selects a top batch
by `risk_batch_exact`, allowing new totals at the next round. Over the whole
trace, the external amortized-operation and peak-storage assumptions give the
stated bounds, including initialization. Jacob–Brodal's hull construction,
geometric predicates, exact page reads and attention evaluation are outside
this reduction. -/
theorem planar_selection_bound {pages : List Page} (hids : pages.Nodup) (hP : 0 < pages.length)
    {tr : Trace Head Page} {last : Head → I.State}
    (hr : Run I (initializeIDs I pages) pages.toFinset tr last)
    {time space : ℕ} (cost : HullBudget I time space) :
    let H := Fintype.card Head
    let P := pages.length
    tr.exact x pages.toFinset ∧ tr.ids.Nodup ∧ tr.ids.toFinset ⊆ pages.toFinset ∧
      Represents I last (pages.toFinset \ tr.ids.toFinset) ∧
      tr.ids.length = tr.sizes.sum ∧ tr.sizes.length ≤ tr.sizes.sum ∧ tr.sizes.sum ≤ P ∧
      (counts H P tr.sizes).Within (H * P) ∧
      cost.totalWork pages tr ≤ (3 * time + 11) * (H * P) * Nat.clog 2 (2 + P) ∧
      cost.words pages tr ≤ (space + 12) * (H * P) := by
  obtain ⟨he, hnd, hsub, hlast, hlen, hrounds, htotal⟩ :=
    run_exact I hr (initializeIDs_exact I pages hids)
  rw [List.toFinset_card_of_nodup hids] at htotal
  have hc := counts_bound (Fintype.card Head) pages.length hrounds htotal
  exact ⟨he, hnd, hsub, hlast, hlen, hrounds, htotal, hc,
    cost.bounds hP hids hnd hsub (hlen.le.trans htotal) hc⟩

end KVReads.RefineKV.Feedback.Selection
