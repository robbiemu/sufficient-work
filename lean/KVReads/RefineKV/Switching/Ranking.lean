module

public import KVReads.RefineKV.Switching.Certificate.Table
import Mathlib.Tactic

/-! Strict Eq. 4 comparisons, independent of tie handling within blocks. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

noncomputable def headScore (w : Fin 4) (h : Fin 6) (S : Finset PageId) (p : PageId) : ℝ :=
  ((table w h).totals S).pageRisk ((table w h).margin p) ((table w h).distortion p)

noncomputable def sharedScore (w : Fin 4) (S : Finset PageId) (p : PageId) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty (fun h => headScore w h S p)

theorem headScore_le_sharedScore (w : Fin 4) (h : Fin 6) (S : Finset PageId) (p : PageId) :
    headScore w h S p ≤ sharedScore w S p :=
  Finset.le_sup' (fun k => headScore w k S p) (Finset.mem_univ h)

private theorem shared_lt {w : Fin 4} {S : Finset PageId} {p q : PageId}
    (hl : ∀ h, headScore w h S q < headScore w h S p) :
    sharedScore w S q < sharedScore w S p := by
  apply (Finset.sup'_lt_iff Finset.univ_nonempty).mpr
  intro h _
  exact (hl h).trans_le (headScore_le_sharedScore w h S p)

theorem headScore_eq (w : Fin 4) (h : Fin 6) (S : Finset PageId) (p : PageId) :
    headScore w h S p =
      let t := (table w h).totals S
      if p ∈ common then t.pageRisk m a
      else if p ∈ decoys then t.pageRisk c f
      else if p ∈ target (blockOf h) then t.pageRisk n b
      else 0 := by
  rcases p with i | ⟨k, i⟩ | i
  · simp [headScore, table, blockValue]
  · by_cases hk : k = blockOf h <;> simp [headScore, table, blockValue, hk, Totals.pageRisk]
  · simp [headScore, table, blockValue]

theorem initial_head_same (w v : Fin 4) (h : Fin 6) (p : PageId) :
    headScore w h ∅ p = headScore v h ∅ p := by
  simp only [headScore_eq, totals_initial]

theorem initial_same (w v : Fin 4) (p : PageId) : sharedScore w ∅ p = sharedScore v ∅ p := by
  unfold sharedScore
  simp_rw [initial_head_same w v]

/-- Initially even a matching B page has less risk than a decoy. -/
private theorem initial_order (w : Fin 4) (h : Fin 6) :
    let t := (table w h).totals ∅
    0 < t.pageRisk n b ∧ t.pageRisk n b < t.pageRisk c f ∧ t.pageRisk c f < t.pageRisk m a := by
  obtain ⟨hm, _, ha, _⟩ := common_bounds
  obtain ⟨hn, hn', hb, hb'⟩ := target_bounds
  obtain ⟨hc, hc', hf, hf'⟩ := decoy_bounds
  let T := 16385 + (160 * m + 64 * n + 96 * c)
  have hT : 160 * 77455 < T := by unfold T; linarith only [hm, hn, hc]
  have hpos : 0 < T := by linarith only [hT]
  rw [totals_initial]
  change 0 < n / T + b / 16385 ∧ n / T + b / 16385 < c / T + f / 16385 ∧
    c / T + f / 16385 < m / T + a / 16385
  have hB : n / T < 8 / 16385 := (div_lt_iff₀ hpos).mpr (by linarith only [hn', hT])
  have hC : 0 < c / T := div_pos (by linarith only [hc]) hpos
  refine ⟨?_, by linarith only [hB, hb', hf, hC], ?_⟩
  · exact add_pos (div_pos (by linarith only [hn]) hpos) (by linarith only [hb])
  · exact add_lt_add (div_lt_div_of_pos_right (by linarith only [hc', hm]) hpos)
      (by linarith only [hf', ha])

theorem initial_head_ranking (w : Fin 4) (h : Fin 6) {p q : PageId}
    (hp : p ∈ common) (hq : q ∉ common) : headScore w h ∅ q < headScore w h ∅ p := by
  obtain ⟨h₀, hB, hC⟩ := initial_order w h
  simp only [headScore_eq, hp, hq, ↓reduceIte]
  split
  · exact hC
  · split
    · exact hB.trans hC
    · exact h₀.trans (hB.trans hC)

theorem initial_head_decoys (w : Fin 4) (h : Fin 6) {p q : PageId}
    (hp : p ∈ decoys) (hq : q ∉ common) (hq' : q ∉ decoys) :
    headScore w h ∅ q < headScore w h ∅ p := by
  have hp' := Finset.disjoint_left.mp disjoint_common_decoys.symm hp
  obtain ⟨h₀, hB, _⟩ := initial_order w h
  simp only [headScore_eq, hp, hp', hq, hq', ↓reduceIte]
  split
  · exact hB
  · exact h₀.trans hB

theorem initial_head_target (w : Fin 4) (h : Fin 6) {p q : PageId}
    (hp : p ∈ target (blockOf h)) (hq : q ∉ common) (hq' : q ∉ decoys)
    (hq'' : q ∉ target (blockOf h)) : headScore w h ∅ q < headScore w h ∅ p := by
  have hp' := Finset.disjoint_left.mp (disjoint_common_target _).symm hp
  have hp'' := Finset.disjoint_left.mp (disjoint_decoys_target _).symm hp
  simp only [headScore_eq, hp, hp', hp'', hq, hq', hq'', ↓reduceIte]
  exact (initial_order w h).1

theorem initial_ranking (w : Fin 4) {p q : PageId} (hp : p ∈ common) (hq : q ∉ common) :
    sharedScore w ∅ q < sharedScore w ∅ p :=
  shared_lt fun h => initial_head_ranking w h hp hq

theorem initial_decoys (w : Fin 4) {p q : PageId}
    (hp : p ∈ decoys) (hq : q ∉ common) (hq' : q ∉ decoys) :
    sharedScore w ∅ q < sharedScore w ∅ p :=
  shared_lt fun h => initial_head_decoys w h hp hq hq'

/-- With A open, the target's risk on a light head exceeds 1/240. -/
theorem refreshed_large (w : Fin 4) (h : Fin 6) (hl : blockOf h = w)
    {p : PageId} (hp : p ∈ target w) : 1 / 240 < headScore w h common p := by
  have hp' := Finset.disjoint_left.mp (disjoint_common_target w).symm hp
  have hp'' := Finset.disjoint_left.mp (disjoint_decoys_target w).symm hp
  simp only [headScore_eq, totals_common, hl, hp, hp', hp'', ↓reduceIte, Totals.pageRisk]
  have hL : 0 < L := by unfold L; linarith only [common_bounds.1]
  have hT : 0 < L + (64 * n + 96 * c) := by
    linarith only [hL, target_bounds.1, decoy_bounds.1]
  have hn : 1 / 240 < n / (L + (64 * n + 96 * c)) :=
    (lt_div_iff₀ hT).mpr (by linarith only [light_dense_upper.2])
  exact hn.trans (lt_add_of_pos_right _ (div_pos (by linarith only [target_bounds.2.2.1]) hL))

private theorem risk_small {z x y : ℝ} (hz : 0 < z) (hx : 0 ≤ x)
    (hs : 1000 * (x + y) < z) :
    x / (z + (64 * n + 96 * c)) + y / z < 1 / 1000 := by
  calc
    _ ≤ x / z + y / z := by gcongr; linarith only [target_bounds.1, decoy_bounds.1]
    _ = (x + y) / z := (add_div ..).symm
    _ < 1 / 1000 := (div_lt_iff₀ hz).mpr (by linarith only [hs])

/-- C on any head and every other B on its matching heavy head have risk below 1/1000. -/
theorem refreshed_small (w : Fin 4) (h : Fin 6) {q : PageId}
    (hq : q ∉ common) (hq' : q ∉ target w) : headScore w h common q < 1 / 1000 := by
  have hm := common_bounds.1
  simp only [headScore_eq, totals_common, hq, ↓reduceIte, Totals.pageRisk]
  by_cases hc : q ∈ decoys
  · rw [ite_eq_left hc]
    have hz : 20000 < (if blockOf h = w then L else U) := by
      split <;> simp only [L, U] <;> linarith only [hm]
    exact risk_small (by linarith only [hz]) (by linarith only [decoy_bounds.1])
      (by linarith only [hz, decoy_bounds.2.1, decoy_bounds.2.2.2])
  rw [ite_eq_right hc]
  by_cases hk : q ∈ target (blockOf h)
  · have hh : blockOf h ≠ w := fun e => hq' (e ▸ hk)
    rw [ite_eq_left hk, ite_eq_right hh]
    have hz : 4551000 < U := by unfold U; linarith only [hm]
    exact risk_small (by linarith only [hz]) (by linarith only [target_bounds.1])
      (by linarith only [hz, target_bounds.2.1, target_bounds.2.2.2])
  · simp [hk]

/-- One refresh after the common block puts B_w ahead of all other unread pages. -/
theorem refreshed_ranking (w : Fin 4) {p q : PageId}
    (hp : p ∈ target w) (hq : q ∉ common) (hq' : q ∉ target w) :
    sharedScore w common q < sharedScore w common p := by
  obtain ⟨h, hl⟩ := exists_light w
  calc
    sharedScore w common q < 1 / 1000 :=
      (Finset.sup'_lt_iff Finset.univ_nonempty).mpr fun k _ => refreshed_small w k hq hq'
    _ < 1 / 240 := by norm_num
    _ < headScore w h common p := refreshed_large w h hl hp
    _ ≤ sharedScore w common p := headScore_le_sharedScore w h common p

end KVReads.RefineKV.Switching
