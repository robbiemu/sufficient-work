module

public import KVReads.RefineKV.Switching.Counts
public import KVReads.RefineKV.Switching.Ranking
import Mathlib.Tactic

/-! Legal initial Eq. 4 orders, sharp switching counts, and the two ranking
checkpoints of the refreshed reader. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

/-- One ranking per head and one shared ranking. -/
abbrev ListId := Fin 6 ⊕ Unit

noncomputable def initialScore (w : Fin 4) (i : ListId) (p : PageId) : ℝ :=
  match i with
  | .inl h => headScore w h ∅ p
  | .inr _ => sharedScore w ∅ p

theorem initialScore_same (w v : Fin 4) (i : ListId) (p : PageId) :
    initialScore w i p = initialScore v i p := by
  cases i with
  | inl h => exact initial_head_same w v h p
  | inr _ => exact initial_same w v p

/-- These permutations are chosen before revealing the world. Each list
may break ties arbitrarily. Only strict score comparisons constrain it. -/
def InitialLists (orders : ListId → PageOrder) : Prop :=
  ∀ i p q, initialScore 0 i q < initialScore 0 i p → orders i p < orders i q

theorem InitialLists.ranks {orders : ListId → PageOrder} (ho : InitialLists orders)
    (w : Fin 4) (i : ListId) {p q : PageId} (hs : initialScore w i q < initialScore w i p) :
    orders i p < orders i q := by
  rw [initialScore_same w 0 i q, initialScore_same w 0 i p] at hs
  exact ho i p q hs

/-- Sorting a world-independent enumeration by negative score supplies legal lists. -/
theorem exists_initialLists : ∃ orders, InitialLists orders := by
  let key (i : ListId) (j : Fin 512) := -initialScore 0 i (serveInTurn.symm j)
  refine ⟨fun i => serveInTurn.trans (Tuple.sort (key i)).symm, ?_⟩
  intro i p q hs
  by_contra! hn
  have h := Tuple.monotone_sort (key i) hn
  simp only [Function.comp_apply, Equiv.trans_apply, Equiv.apply_symm_apply, key,
    Equiv.symm_apply_apply, neg_le_neg_iff] at h
  exact (not_le.mpr hs) h

variable {orders : ListId → PageOrder}

private theorem InitialLists.common_first (ho : InitialLists orders) (i : ListId)
    {p q : PageId} (hp : p ∈ common) (hq : q ∉ common) : orders i p < orders i q := by
  apply ho
  cases i with
  | inl h => exact initial_head_ranking 0 h hp hq
  | inr _ => exact initial_ranking 0 hp hq

private theorem InitialLists.decoys_before (ho : InitialLists orders) (i : ListId)
    {p q : PageId} (hp : p ∈ decoys) (hq : q ∉ common) (hq' : q ∉ decoys) :
    orders i p < orders i q := by
  apply ho
  cases i with
  | inl h => exact initial_head_decoys 0 h hp hq hq'
  | inr _ => exact initial_decoys 0 hp hq hq'

/-- The bound applies pathwise to any choice of lists, including choices
based on all exact observations or even advance knowledge of the world. -/
theorem initialSwitch_stop_lower {w : Fin 4} {S : Finset PageId}
    (ho : InitialLists orders) (hS : Reachable orders S) (hp : enough w S) : 315 ≤ S.card := by
  refine switching_lower ?_ hS hp
  intro i p q hd ht
  exact ho.decoys_before i hd (Finset.disjoint_left.mp (disjoint_common_target w).symm ht)
    (Finset.disjoint_left.mp (disjoint_decoys_target w).symm ht)

/-- A set strictly preceding its complement fills the prefix of its own size. -/
private theorem prefix_of_precedes (order : PageOrder) (T : Finset PageId)
    (hp : ∀ p ∈ T, ∀ q ∉ T, order p < order q) : openingPrefix order T.card = T := by
  have hcard : T.card ≤ 512 := (Finset.card_le_univ T).trans_eq pageId_card
  apply Finset.eq_of_subset_of_card_le
  · intro q hq
    by_contra hnot
    have hsub : T ⊆ openingPrefix order (order q).val :=
      fun p ht => (mem_prefix ..).mpr (hp p ht q hnot)
    have hle := Finset.card_le_card hsub
    rw [card_prefix] at hle
    rw [mem_prefix] at hq
    omega
  · rw [card_prefix, min_eq_left hcard]

theorem InitialLists.prefix_common (ho : InitialLists orders) (i : ListId) :
    openingPrefix (orders i) 160 = common := by
  simpa only [card_common] using
    prefix_of_precedes (orders i) common (fun _ hp _ hq => ho.common_first i hp hq)

private theorem InitialLists.prefix_head (ho : InitialLists orders) (h : Fin 6) :
    openingPrefix (orders (.inl h)) 320 = (common ∪ decoys) ∪ target (blockOf h) := by
  have hd : Disjoint (common ∪ decoys) (target (blockOf h)) :=
    (disjoint_common_target _).sup_left (disjoint_decoys_target _)
  have hk : ((common ∪ decoys) ∪ target (blockOf h)).card = 320 := by
    rw [Finset.card_union_of_disjoint hd, Finset.card_union_of_disjoint disjoint_common_decoys,
      card_common, card_decoys, card_target]
  rw [← hk]
  apply prefix_of_precedes
  intro p hp q hq
  simp only [Finset.mem_union, not_or] at hp hq
  rcases hp with (hp | hp) | hp
  · exact ho.common_first _ hp hq.1.1
  · exact ho.decoys_before _ hp hq.1.1 hq.1.2
  · exact ho (.inl h) p q (initial_head_target 0 h hp hq.1.1 hq.1.2 hq.2)

/-- First consume the shared list through A. After feedback identifies a
light head, walk its initial list, skipping pages already open. -/
def switchedSet (orders : ListId → PageOrder) (h : Fin 6) (k : ℕ) : Finset PageId :=
  openingPrefix (orders (.inr ())) 160 ∪ openingPrefix (orders (.inl h)) k

private theorem switched_attains (ho : InitialLists orders) (w : Fin 4) (h : Fin 6)
    (hl : blockOf h = w) {k : ℕ} (hk : 315 ≤ k) (hk' : k ≤ 320) :
    Reachable orders (switchedSet orders h k) ∧ enough w (switchedSet orders h k) ∧
      (switchedSet orders h k).card = k := by
  have hr : Reachable orders (openingPrefix (orders (.inr ())) 160) := by
    simpa using (Reachable.empty : Reachable orders ∅).appendPrefix (.inr ()) 160
  refine ⟨hr.appendPrefix (.inl h) k, ?_⟩
  let S := openingPrefix (orders (.inl h)) k
  have ha : common ⊆ S := by
    rw [← ho.prefix_common (.inl h)]
    exact prefix_mono _ (by omega)
  have heq : switchedSet orders h k = S := by
    rw [switchedSet, ho.prefix_common]
    exact Finset.union_eq_right.mpr ha
  rw [heq]
  have hcard : S.card = k := by rw [show S = _ from rfl, card_prefix, min_eq_left (by omega)]
  refine ⟨⟨ha, ?_⟩, hcard⟩
  have hall : S ⊆ (common ∪ decoys) ∪ target w := by
    rw [← hl, ← ho.prefix_head h]
    exact prefix_mono _ hk'
  have hsub : S ⊆ (common ∪ decoys) ∪ (S ∩ target w) := by
    intro p hp
    rcases Finset.mem_union.mp (hall hp) with hpre | ht
    · exact Finset.mem_union_left _ hpre
    · exact Finset.mem_union_right _ (Finset.mem_inter.mpr ⟨hp, ht⟩)
  have hle := (Finset.card_le_card hsub).trans (Finset.card_union_le _ _)
  rw [hcard, Finset.card_union_of_disjoint disjoint_common_decoys, card_common, card_decoys] at hle
  omega

theorem initialSwitch_attains (ho : InitialLists orders) (w : Fin 4) (h : Fin 6)
    (hl : blockOf h = w) :
    Reachable orders (switchedSet orders h 315) ∧ enough w (switchedSet orders h 315) ∧
      (switchedSet orders h 315).card = 315 :=
  switched_attains ho w h hl le_rfl (by decide)

theorem initialSwitch_grid_attains (ho : InitialLists orders) (w : Fin 4) (h : Fin 6)
    (hl : blockOf h = w) :
    Reachable orders (switchedSet orders h 320) ∧ enough w (switchedSet orders h 320) ∧
      (switchedSet orders h 320).card = 320 :=
  switched_attains ho w h hl (by decide) le_rfl

/-- Each page taken in the first stage maximizes the initial shared score. -/
theorem adaptive_before_max (w : Fin 4) {p q : PageId} (hp : (adaptiveOrder w p).val < 160) :
    sharedScore w ∅ q ≤ sharedScore w ∅ p := by
  have ha : p ∈ common := by rw [← adaptive_prefix_common w, mem_prefix]; exact hp
  by_cases hq : q ∈ common
  · simp only [sharedScore, headScore_eq, ha, hq, ↓reduceIte, le_refl]
  · exact (initial_ranking w ha hq).le

private theorem target_score_same (w : Fin 4) {p q : PageId}
    (hp : p ∈ target w) (hq : q ∈ target w) :
    sharedScore w common p = sharedScore w common q := by
  obtain ⟨i, _, rfl⟩ := Finset.mem_map.mp hp
  obtain ⟨j, _, rfl⟩ := Finset.mem_map.mp hq
  change sharedScore w common (.inr (.inl (w, i))) =
    sharedScore w common (.inr (.inl (w, j)))
  simp only [sharedScore, headScore_eq, inr_not_mem_common, b_not_mem_decoys, b_mem_target,
    ↓reduceIte]

/-- Freeze the refreshed scores at A. Every page selected through the grid
stop maximizes that score over all pages still closed at the refresh. -/
theorem adaptive_after_max (w : Fin 4) {p q : PageId}
    (hp : 160 ≤ (adaptiveOrder w p).val) (hp' : (adaptiveOrder w p).val < 224)
    (hq : q ∉ common) : sharedScore w common q ≤ sharedScore w common p := by
  have ha : p ∉ common := by rw [← adaptive_prefix_common w, mem_prefix]; exact not_lt.mpr hp
  have ht : p ∈ target w := by
    have hm : p ∈ common ∪ target w := by rw [← adaptive_prefix_target, mem_prefix]; exact hp'
    exact (Finset.mem_union.mp hm).resolve_left ha
  by_cases hq' : q ∈ target w
  · exact (target_score_same w hq' ht).le
  · exact (refreshed_ranking w ht hq hq').le

end KVReads.RefineKV.Switching
