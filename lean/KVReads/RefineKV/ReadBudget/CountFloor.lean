module

public import KVReads.RefineKV.State
public import KVReads.RefineKV.ReadBudget.Count
import Mathlib.Tactic

/-! The order-independent lower bound with a count of whole pages. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

variable {Page : Type*} [Fintype Page] [DecidableEq Page]

noncomputable def topSum (w : Page → ℝ) (k : ℕ) : ℝ :=
  ∑ p ∈ topPages Finset.univ w k, w p

namespace PageTable

/-- Give each term its own upper bound on the weight removed by opening pages. -/
noncomputable def relaxedTotals (a : PageTable Page) (gainUpper marginUpper distortionUpper : ℝ) :
    Totals ℝ :=
  ⟨a.initialMass + gainUpper,
    (∑ p, a.margin p) - marginUpper, (∑ p, a.distortion p) - distortionUpper⟩

theorem relaxedBound_le (a : PageTable Page) (h : a.Valid) (opened : Finset Page)
    {g m d : ℝ}
    (hGain : (∑ p ∈ opened, a.gain p) ≤ g)
    (hMargin : (∑ p ∈ opened, a.margin p) ≤ m)
    (hDistortion : (∑ p ∈ opened, a.distortion p) ≤ d)
    (hMTotal : m ≤ ∑ p, a.margin p) (hDTotal : d ≤ ∑ p, a.distortion p) :
    (a.relaxedTotals g m d).bound ≤ (a.totals opened).bound := by
  apply Totals.bound_le (totals_mass_pos h opened)
  · exact sub_nonneg.mpr hMTotal
  · exact sub_nonneg.mpr hDTotal
  · exact add_le_add_right hGain _
  · have hm : (∑ p ∈ Finset.univ \ opened, a.margin p) +
        (∑ p ∈ opened, a.margin p) = ∑ p, a.margin p :=
      Finset.sum_sdiff (Finset.subset_univ opened)
    change (∑ p, a.margin p) - m ≤ ∑ p ∈ Finset.univ \ opened, a.margin p
    linarith
  · have hd : (∑ p ∈ Finset.univ \ opened, a.distortion p) +
        (∑ p ∈ opened, a.distortion p) = ∑ p, a.distortion p :=
      Finset.sum_sdiff (Finset.subset_univ opened)
    change (∑ p, a.distortion p) - d ≤ ∑ p ∈ Finset.univ \ opened, a.distortion p
    linarith

private theorem count_relaxation_le_bound (a : PageTable Page) (h : a.Valid)
    (opened : Finset Page) {k : ℕ} (hk : opened.card = k) (gainUpper : Page → ℝ)
    (hUpper : ∀ p, a.gain p ≤ gainUpper p) :
    (a.relaxedTotals (topSum gainUpper k) (topSum a.margin k) (topSum a.distortion k)).bound
      ≤ (a.totals opened).bound := by
  apply a.relaxedBound_le h opened
  · exact (Finset.sum_le_sum fun p _ => hUpper p).trans
      (sum_le_topPages (Finset.subset_univ opened) hk)
  · exact sum_le_topPages (Finset.subset_univ opened) hk
  · exact sum_le_topPages (Finset.subset_univ opened) hk
  · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      fun p _ _ => h.margin_nonneg p
  · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      fun p _ _ => h.distortion_nonneg p

/-- The count lower bound with the true page gains. -/
noncomputable def countFloor (a : PageTable Page) (k : ℕ) : ℝ :=
  (a.relaxedTotals (topSum a.gain k) (topSum a.margin k) (topSum a.distortion k)).bound

theorem countFloor_le_bound (a : PageTable Page) (h : a.Valid) (opened : Finset Page)
    {k : ℕ} (hk : opened.card = k) :
    a.countFloor k ≤ (a.totals opened).bound :=
  a.count_relaxation_le_bound h opened hk a.gain fun _ => le_rfl

/-- Using the margins as upper bounds on the gains lets the auditor use
the closed-page coefficients in place of exact masses. -/
noncomputable def countFloorFromMargins (a : PageTable Page) (k : ℕ) : ℝ :=
  (a.relaxedTotals (topSum a.margin k) (topSum a.margin k) (topSum a.distortion k)).bound

theorem countFloorFromMargins_le_bound (a : PageTable Page) (h : a.Valid)
    (opened : Finset Page) {k : ℕ} (hk : opened.card = k) :
    a.countFloorFromMargins k ≤ (a.totals opened).bound :=
  a.count_relaxation_le_bound h opened hk a.margin h.gain_le_margin

theorem countFloor_le_bound_of_card_le (a : PageTable Page) (h : a.Valid)
    (opened : Finset Page) {k : ℕ} (hk : opened.card ≤ k) (hTotal : k ≤ Fintype.card Page) :
    a.countFloor k ≤ (a.totals opened).bound := by
  obtain ⟨more, hContains, _, hCard⟩ :=
    Finset.exists_subsuperset_card_eq (Finset.subset_univ opened) hk (by simpa using hTotal)
  exact (a.countFloor_le_bound h more hCard).trans (bound_antitone h hContains)

end PageTable

/-- A failing head rejects a shared open set of at most the audited count. -/
theorem sharedCountFloor_reject {Head : Type*} (a : Head → PageTable Page)
    (h : ∀ i, (a i).Valid) {k : ℕ} (hk : k ≤ Fintype.card Page)
    (opened : Finset Page) (hCount : opened.card ≤ k) {tolerance : ℝ}
    (hReject : ∃ i, tolerance < (a i).countFloor k) :
    ∃ i, tolerance < ((a i).totals opened).bound := by
  obtain ⟨i, hi⟩ := hReject
  exact ⟨i, hi.trans_le ((a i).countFloor_le_bound_of_card_le (h i) opened hCount hk)⟩

end KVReads.RefineKV
