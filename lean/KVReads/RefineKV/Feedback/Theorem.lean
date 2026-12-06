module

public import KVReads.RefineKV.Feedback.Witness
public import KVReads.RefineKV.Feedback.Observation
public import KVReads.RefineKV.Feedback.Ledger
import Mathlib.Tactic

/-! The quartet theorem, in the order of the manuscript. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

private theorem initial_maximizer (w : Fin 4) {p q : PageId} (hp : p ∈ common) :
    sharedScore (actualTable w) ∅ q ≤ sharedScore (actualTable w) ∅ p := by
  by_cases hq : q ∈ common
  · cases p with
    | inr a => exact (inr_not_mem_common a.1 a.2 hp).elim
    | inl i =>
        cases q with
        | inr a => exact (inr_not_mem_common a.1 a.2 hq).elim
        | inl j => simp [sharedScore, headScore, actualTable_eq, table, blockValue]
  · exact (concrete_initial_ranking w hp hq).le

private theorem refreshed_maximizer (w : Fin 4) {p q : PageId} (hp : p ∈ target w)
    (hq : q ∉ common) :
    sharedScore (actualTable w) common q ≤ sharedScore (actualTable w) common p := by
  by_cases ht : q ∈ target w
  · cases p with
    | inl i => exact (inl_not_mem_target w i hp).elim
    | inr a =>
        cases q with
        | inl i => exact (inl_not_mem_target w i ht).elim
        | inr b =>
            obtain ⟨x, i⟩ := a
            obtain ⟨y, j⟩ := b
            simp only [inr_mem_target] at hp ht
            subst x
            subst y
            exact le_rfl
  · exact (concrete_refreshed_ranking w hp hq ht).le

/-- A permissible ranking of the first 256 reads, with all scores evaluated
before the first exact prompt-page read. -/
theorem before_refresh_is_maximizer (w : Fin 4) {p : PageId}
    (hp : (adaptiveOrder w p).val < 256) (q : PageId) :
    sharedScore (actualTable w) ∅ q ≤ sharedScore (actualTable w) ∅ p := by
  apply initial_maximizer w
  rw [← adaptive_prefix_common w, mem_openingPrefix]
  exact hp

/-- The next 64 reads are maxima of the refreshed ranking, whose scores use
the exact masses obtained from A. Ties within the revealed block are immaterial. -/
theorem after_refresh_is_maximizer (w : Fin 4) {p q : PageId}
    (hp₁ : 256 ≤ (adaptiveOrder w p).val) (hp₂ : (adaptiveOrder w p).val < 320)
    (hq : 256 ≤ (adaptiveOrder w q).val) :
    sharedScore (actualTable w) common q ≤ sharedScore (actualTable w) common p := by
  have notCommon (x : PageId) (hx : 256 ≤ (adaptiveOrder w x).val) : x ∉ common := by
    rw [← adaptive_prefix_common w, mem_openingPrefix]
    exact Nat.not_lt.mpr hx
  have hp : p ∈ openingPrefix (adaptiveOrder w) 320 := (mem_openingPrefix ..).2 hp₂
  rw [adaptive_prefix_target w, Finset.mem_union] at hp
  exact refreshed_maximizer w (hp.resolve_left (notCommon p hp₁)) (notCommon q hq)

/-- No grid checkpoint earlier than 320 can pass, for any opening order. -/
theorem no_earlier_grid_stop (w : Fin 4) (order : PageOrder) {k : ℕ}
    (hk : onGrid k) (hpass : passes w (openingPrefix order k)) : 320 ≤ k := by
  have hcard : (openingPrefix order k).card = k := by
    rw [card_openingPrefix, min_eq_left hk.1]
  have hg : onGrid (openingPrefix order k).card := hcard.symm ▸ hk
  have h := enough_grid_card ((concrete_passes_iff ..).mp hpass) hg
  exact hcard ▸ h

theorem adaptive_passes (w : Fin 4) : passes w (openingPrefix (adaptiveOrder w) 320) :=
  (concrete_passes_iff ..).mpr (adaptive_enough w)

/-- The one-refresh reader attains the earliest grid stop in every cache. -/
theorem adaptive_first_grid_stop (w : Fin 4) {k : ℕ} (hk : onGrid k) :
    passes w (openingPrefix (adaptiveOrder w) k) ↔ 320 ≤ k := by
  refine ⟨no_earlier_grid_stop w (adaptiveOrder w) hk, fun h ↦ ?_⟩
  exact (concrete_passes_iff ..).mpr
    (enough_mono (adaptive_enough w) (openingPrefix_mono _ h))

/-- The exact stops of a single initial order attaining all four lower bounds. -/
theorem optimal_common_stops (w : Fin 4) (k : ℕ) :
    passes w (openingPrefix serveInTurn k) ↔ firstPass w ≤ k :=
  (concrete_passes_iff ..).trans (serveInTurn_enough_iff w k)

theorem optimal_common_grid_stops (w : Fin 4) {k : ℕ} (hk : onGrid k) :
    passes w (openingPrefix serveInTurn k) ↔ gridPass w ≤ k :=
  (concrete_passes_iff ..).trans (serveInTurn_grid_iff w hk)

/-- The sorted successful prefix lengths obey the manuscript's sharp bound
even when the reader can stop after each page. -/
theorem fixed_ranked_stop_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, passes w (openingPrefix order (K w)))
    (σ : Equiv.Perm (Fin 4)) (hs : Monotone (K ∘ σ)) (j : Fin 4) :
    firstPass j ≤ K (σ j) :=
  ranked_lower order K (fun w ↦ (concrete_passes_iff ..).mp (h w)) σ hs j

theorem fixed_mean_stop_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, passes w (openingPrefix order (K w))) : 797 / 2 ≤ mean K :=
  fixed_mean_lower order K (fun w ↦ (concrete_passes_iff ..).mp (h w))

theorem fixed_grid_mean_stop_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, passes w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w)) :
    408 ≤ mean K :=
  fixed_grid_mean_lower order K (fun w ↦ (concrete_passes_iff ..).mp (h w)) hg

/-- A reader whose page order depends only on the initial observations uses one
common order. Its stopping counts may vary with the observed exact reads.
Even with every-page checks and free planning, its mean raw page charge
exceeds the entire refresh bill. On the grid the matched cost gap is larger. -/
theorem feedback_separation (policy : Observation → PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, K w ≤ 512 ∧ passes w (openingPrefix (policy (observations w)) (K w))) :
    (refreshBytes 320 : ℚ) + 159920 ≤ mean (rawBytes ∘ K) ∧
    ((∀ w, onGrid (K w)) →
      (refreshBytes 320 : ℚ) + 1351384 ≤ mean (fixedBytes ∘ K)) := by
  let order := policy (observations 0)
  have hpass (w : Fin 4) : enough w (openingPrefix order (K w)) := by
    have hp := (h w).2
    rw [initial_decision_eq policy w 0] at hp
    exact (concrete_passes_iff ..).mp hp
  exact ⟨raw_margin order K hpass, matched_margin order K hpass⟩

end KVReads.RefineKV.Feedback
