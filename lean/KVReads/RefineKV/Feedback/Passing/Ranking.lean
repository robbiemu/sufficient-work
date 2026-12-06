module

public import KVReads.RefineKV.Feedback.Passing.Estimates
import Mathlib.Tactic

/-! Strict score separation across blocks at the two ranking checkpoints. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

noncomputable def headScore (t : PageTable PageId) (S : Finset PageId) (p : PageId) : ℝ :=
  (t.totals S).pageRisk (t.margin p) (t.distortion p)

/-- Maximum of the normalized risks across all six sharing heads. -/
noncomputable def sharedScore (t : Fin 6 → PageTable PageId)
    (S : Finset PageId) (p : PageId) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty (fun h => headScore (t h) S p)

theorem headScore_le_sharedScore (t : Fin 6 → PageTable PageId)
    (S : Finset PageId) (p : PageId) (h : Fin 6) :
    headScore (t h) S p ≤ sharedScore t S p :=
  Finset.le_sup' (fun k => headScore (t k) S p) (Finset.mem_univ h)

private theorem blockValue_lt {p q : PageId} (hp : p ∈ common) (hq : q ∉ common)
    (j : Fin 4) {a b : ℝ} (hb : 0 < b) (hba : b < a) :
    blockValue j a b q < blockValue j a b p := by
  have hp' := Finset.disjoint_left.mp (disjoint_common_target j) hp
  simp only [blockValue_eq, hp, hq, hp', ↓reduceIte, add_zero, zero_add]
  split
  · exact hba
  · exact hb.trans hba

/-- Both coefficients on A strictly dominate those on any B page on each head. -/
theorem initial_head_ranking {c : Coefficients} (hc : CoefficientBounds c)
    (w : Fin 4) (h : Fin 6) {p q : PageId} (hp : p ∈ common) (hq : q ∉ common) :
    headScore (table c w h) ∅ q < headScore (table c w h) ∅ p := by
  have hv := table_valid hc w h
  have hZ := PageTable.totals_mass_pos hv ∅
  have hM : 0 ≤ ((table c w h).totals ∅).margin :=
    Finset.sum_nonneg (s := Finset.univ \ ∅) fun i _ => hv.margin_nonneg i
  have hnm : c.n < c.m := by linarith only [hc.m_lower, hc.n_pos]
  exact add_lt_add
    (div_lt_div_of_pos_right (blockValue_lt hp hq (blockOf h) hc.n_pos hnm)
      (add_pos_of_pos_of_nonneg hZ hM))
    (div_lt_div_of_pos_right (blockValue_lt hp hq (blockOf h) hc.b_pos hc.distortion_lt) hZ)

theorem initial_ranking (c : Fin 6 → Coefficients) (hc : ∀ h, CoefficientBounds (c h))
    (w : Fin 4) {p q : PageId} (hp : p ∈ common) (hq : q ∉ common) :
    sharedScore (fun h => table (c h) w h) ∅ q < sharedScore (fun h => table (c h) w h) ∅ p := by
  apply (Finset.sup'_lt_iff Finset.univ_nonempty).mpr
  intro h _
  exact (initial_head_ranking (hc h) w h hp hq).trans_le
    (headScore_le_sharedScore (fun k => table (c k) w k) ∅ p h)

/-- After A, a head scores only its own B block. -/
theorem refreshed_head_score (c : Coefficients) (w : Fin 4) (h : Fin 6)
    {p : PageId} (hp : p ∉ common) :
    headScore (table c w h) common p =
      if p ∈ target (blockOf h) then
        let z := if blockOf h = w then c.L else c.U
        c.n / (z + 64 * c.n) + c.b / z
      else 0 := by
  rw [headScore, totals_common]
  by_cases hb : p ∈ target (blockOf h) <;> simp [Totals.pageRisk, table, blockValue_eq, hp, hb]

/-- An arbitrary light head wins over every head scoring an off-target B page.
This leaves the tie order within each block unrestricted. -/
theorem refreshed_ranking (c : Fin 6 → Coefficients) (hc : ∀ h, CoefficientBounds (c h))
    (w : Fin 4) {p q : PageId} (hp : p ∈ target w) (hq : q ∉ common) (hq' : q ∉ target w) :
    sharedScore (fun h => table (c h) w h) common q <
      sharedScore (fun h => table (c h) w h) common p := by
  have hp' := Finset.disjoint_left.mp (disjoint_common_target w).symm hp
  obtain ⟨h, hl⟩ := exists_light w
  have hlarge : 1 / 315 < headScore (table (c h) w h) common p := by
    rw [refreshed_head_score _ _ _ hp']
    simpa [hl, hp] using light_score (hc h)
  have hsmall : sharedScore (fun k => table (c k) w k) common q < 36 / 100000 := by
    apply (Finset.sup'_lt_iff Finset.univ_nonempty).mpr
    intro k _
    rw [refreshed_head_score _ _ _ hq]
    by_cases hk : q ∈ target (blockOf k)
    · have hheavy : blockOf k ≠ w := fun e => hq' (e ▸ hk)
      simpa [hk, hheavy] using heavy_score (hc k)
    · simp [hk]
  exact hsmall.trans ((show (36 : ℝ) / 100000 < 1 / 315 by norm_num).trans
    (hlarge.trans_le (headScore_le_sharedScore (fun k => table (c k) w k) common p h)))

end KVReads.RefineKV.Feedback
