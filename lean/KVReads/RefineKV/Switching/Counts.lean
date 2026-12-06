module

public import KVReads.RefineKV.Switching.Layout
public import KVReads.RefineKV.Switching.Prefix
public import KVReads.RefineKV.Feedback.Prefix
import Mathlib.Tactic

/-! Sharp opening counts for the decoy construction. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Switching

open Feedback (onGrid mean mean_mono mean_reindex)

abbrev PageOrder := PageId ≃ Fin 512

theorem enough_worlds_card (W : Finset (Fin 4)) (S : Finset PageId) (hne : W.Nonempty)
    (h : ∀ w ∈ W, enough w S) : 160 + 59 * W.card ≤ S.card := by
  let opened := fun w => S ∩ target w
  have hp : (W : Set (Fin 4)).PairwiseDisjoint opened := by
    intro v _ w _ hvw
    exact Disjoint.mono Finset.inter_subset_right Finset.inter_subset_right
      (disjoint_target_of_ne hvw)
  have hd : Disjoint common (W.biUnion opened) :=
    (Finset.disjoint_biUnion_right ..).2 fun w _ =>
      Disjoint.mono_right Finset.inter_subset_right (disjoint_common_target w)
  obtain ⟨w, hw⟩ := hne
  have hsub : common ∪ W.biUnion opened ⊆ S :=
    Finset.union_subset (h w hw).1
      (Finset.biUnion_subset.mpr fun _ _ => Finset.inter_subset_left)
  calc
    160 + 59 * W.card = common.card + ∑ _w ∈ W, 59 := by simp [card_common, Nat.mul_comm]
    _ ≤ common.card + ∑ v ∈ W, (opened v).card :=
      Nat.add_le_add_left (Finset.sum_le_sum fun v hv => (h v hv).2) _
    _ = (common ∪ W.biUnion opened).card := by
      rw [Finset.card_union_of_disjoint hd, Finset.card_biUnion hp]
    _ ≤ S.card := Finset.card_le_card hsub

theorem enough_card {w : Fin 4} {S : Finset PageId} (h : enough w S) : 219 ≤ S.card := by
  simpa using enough_worlds_card {w} S (by simp) (by simpa using h)

theorem enough_grid_card {w : Fin 4} {S : Finset PageId} (h : enough w S)
    (hg : onGrid S.card) : 224 ≤ S.card := by
  have := enough_card h
  have := hg.2
  omega

/-- Lower bound at rank `j.val + 1`, attained in cache `j` by `serveInTurn`. -/
def firstPass (j : Fin 4) : ℕ := 160 + 59 * (j.val + 1)

def gridPass (j : Fin 4) : ℕ := 16 * ((firstPass j + 15) / 16)

theorem gridPass_onGrid (j : Fin 4) : onGrid (gridPass j) := by
  unfold onGrid gridPass firstPass
  omega

theorem gridPass_le_iff (j : Fin 4) {k : ℕ} (hg : onGrid k) :
    gridPass j ≤ k ↔ firstPass j ≤ k := by
  have := hg.2
  unfold gridPass
  omega

/-- Any sorting permutation works, including any ordering of tied counts. -/
theorem ranked_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (σ : Equiv.Perm (Fin 4))
    (hs : Monotone (K ∘ σ)) (j : Fin 4) : firstPass j ≤ K (σ j) := by
  let W := (Finset.Iic j).image σ
  have hne : W.Nonempty := ⟨σ j, Finset.mem_image.mpr ⟨j, by simp, rfl⟩⟩
  have hcard : W.card = j.val + 1 := by
    rw [show W = (Finset.Iic j).image σ from rfl, Finset.card_image_of_injective _ σ.injective,
      Fin.card_Iic]
  have hall : ∀ w ∈ W, enough w (openingPrefix order (K (σ j))) := by
    intro w hw
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hw
    exact enough_mono (h (σ i)) (prefix_mono order (hs (Finset.mem_Iic.mp hi)))
  have hc := enough_worlds_card W _ hne hall
  rw [hcard, card_prefix] at hc
  exact hc.trans (min_le_left ..)

theorem ranked_grid_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w))
    (σ : Equiv.Perm (Fin 4)) (hs : Monotone (K ∘ σ)) (j : Fin 4) :
    gridPass j ≤ K (σ j) :=
  (gridPass_le_iff j (hg (σ j))).2 (ranked_lower order K h σ hs j)

theorem firstPass_counts :
    (firstPass 0, firstPass 1, firstPass 2, firstPass 3) = (219, 278, 337, 396) := rfl

theorem gridPass_counts :
    (gridPass 0, gridPass 1, gridPass 2, gridPass 3) = (224, 288, 352, 400) := rfl

theorem firstPass_mean : mean firstPass = 615 / 2 := by
  norm_num [mean, Fin.sum_univ_four, firstPass]

theorem gridPass_mean : mean gridPass = 316 := by
  norm_num [mean, Fin.sum_univ_four, gridPass, firstPass]

theorem fixed_mean_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) : 615 / 2 ≤ mean K := by
  rw [← firstPass_mean, ← mean_reindex K (Tuple.sort K)]
  exact mean_mono (ranked_lower order K h (Tuple.sort K) (Tuple.monotone_sort K))

theorem fixed_grid_mean_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w)) :
    316 ≤ mean K := by
  rw [← gridPass_mean, ← mean_reindex K (Tuple.sort K)]
  exact mean_mono (ranked_grid_lower order K h hg (Tuple.sort K) (Tuple.monotone_sort K))

/-- Attach C after the four B blocks in a chosen order. -/
def withDecoys (rest : Fin 4 × Fin 64 ≃ Fin 256) :
    (Fin 4 × Fin 64) ⊕ Fin 96 ≃ Fin 352 :=
  (rest.sumCongr (Equiv.refl _)).trans finSumFinEquiv

/-- Positions 0 through 159 are the common pages in ID order. -/
def commonFirst (rest : Fin 4 × Fin 64 ≃ Fin 256) : PageOrder :=
  ((Equiv.refl _).sumCongr (withDecoys rest)).trans finSumFinEquiv

theorem commonFirst_prefix (rest : Fin 4 × Fin 64 ≃ Fin 256) :
    openingPrefix (commonFirst rest) 160 = common := by
  ext p
  rcases p with i | q
  · rw [mem_prefix]
    change i.val < 160 ↔ Sum.inl i ∈ common
    simp
  · rw [mem_prefix]
    change 160 + (withDecoys rest q).val < 160 ↔ Sum.inr q ∈ common
    simp

/-- Split each target into 59 pages and five more. Place the four large
pieces first, in cache order, then the four small pieces. -/
def serveInTurn : PageOrder :=
  commonFirst <| calc
    Fin 4 × Fin 64 ≃ Fin 4 × (Fin 59 ⊕ Fin 5) :=
      (Equiv.refl _).prodCongr (finSumFinEquiv (m := 59) (n := 5)).symm
    _ ≃ (Fin 4 × Fin 59) ⊕ (Fin 4 × Fin 5) := Equiv.prodSumDistrib _ _ _
    _ ≃ Fin 236 ⊕ Fin 20 := finProdFinEquiv.sumCongr finProdFinEquiv
    _ ≃ Fin 256 := finSumFinEquiv

theorem serveInTurn_position (w : Fin 4) (i : Fin 59) :
    (serveInTurn (Sum.inr (Sum.inl (w, i.castAdd 5)))).val = 160 + (i.val + 59 * w.val) := by
  simp [serveInTurn, commonFirst, withDecoys]
  rw [finSumFinEquiv_symm_apply_castAdd]
  rfl

theorem enough_of_first_targets (w : Fin 4) (order : PageOrder) (k : ℕ)
    (hc : common ⊆ openingPrefix order k)
    (ht : ∀ i : Fin 59, (order (Sum.inr (Sum.inl (w, i.castAdd 5)))).val < k) :
    enough w (openingPrefix order k) := by
  refine ⟨hc, ?_⟩
  let page : Fin 59 → PageId := fun i => Sum.inr (Sum.inl (w, i.castAdd 5))
  have hinj : Function.Injective page := by
    intro i j he
    apply Fin.ext
    exact congrArg (fun b : Fin 64 => b.val)
      (Prod.mk.inj (Sum.inl.inj (Sum.inr.inj he))).2
  have hsub : Finset.univ.image page ⊆ openingPrefix order k ∩ target w := by
    intro p hp
    obtain ⟨i, _, rfl⟩ := Finset.mem_image.mp hp
    exact Finset.mem_inter.mpr ⟨(mem_prefix ..).mpr (ht i), (b_mem_target ..).mpr rfl⟩
  simpa [Finset.card_image_of_injective _ hinj] using Finset.card_le_card hsub

theorem serveInTurn_enough (w : Fin 4) :
    enough w (openingPrefix serveInTurn (firstPass w)) := by
  apply enough_of_first_targets
  · rw [← show openingPrefix serveInTurn 160 = common from commonFirst_prefix _]
    exact prefix_mono _ (by unfold firstPass; omega)
  · intro i
    rw [serveInTurn_position]
    unfold firstPass
    omega

/-- An earlier pass would put all caches through `w` into the prefix just
before `firstPass w`, violating the same disjoint union bound. -/
theorem serveInTurn_enough_iff (w : Fin 4) (k : ℕ) :
    enough w (openingPrefix serveInTurn k) ↔ firstPass w ≤ k := by
  constructor
  · intro h
    by_contra! hearly
    have hall : ∀ v ∈ Finset.Iic w,
        enough v (openingPrefix serveInTurn (firstPass w - 1)) := by
      intro v hv
      rcases (Finset.mem_Iic.mp hv).eq_or_lt with rfl | hlt
      · exact enough_mono h (prefix_mono _ (by omega))
      · exact enough_mono (serveInTurn_enough v)
          (prefix_mono _ (by unfold firstPass; omega))
    have hc := enough_worlds_card _ _ ⟨w, Finset.mem_Iic.mpr le_rfl⟩ hall
    rw [Fin.card_Iic, card_prefix] at hc
    unfold firstPass at hc
    omega
  · exact fun hk => enough_mono (serveInTurn_enough w) (prefix_mono _ hk)

theorem serveInTurn_grid_iff (w : Fin 4) {k : ℕ} (hg : onGrid k) :
    enough w (openingPrefix serveInTurn k) ↔ gridPass w ≤ k := by
  rw [serveInTurn_enough_iff, gridPass_le_iff w hg]

/-- After opening A, put the target of the revealed cache first. -/
def adaptiveOrder (w : Fin 4) : PageOrder :=
  commonFirst (((Equiv.swap w 0).prodCongr (Equiv.refl _)).trans finProdFinEquiv)

theorem adaptive_prefix_common (w : Fin 4) :
    openingPrefix (adaptiveOrder w) 160 = common :=
  commonFirst_prefix _

theorem adaptive_prefix_before_refresh (v w : Fin 4) {k : ℕ} (hk : k ≤ 160) :
    openingPrefix (adaptiveOrder v) k = openingPrefix (adaptiveOrder w) k := by
  have hsub (u : Fin 4) : openingPrefix (adaptiveOrder u) k ⊆ common := by
    rw [← adaptive_prefix_common u]
    exact prefix_mono _ hk
  ext p
  rcases p with i | i
  · simp only [mem_prefix]
    rfl
  · have hnot (u : Fin 4) : Sum.inr i ∉ openingPrefix (adaptiveOrder u) k :=
      fun h => inr_not_mem_common i (hsub u h)
    exact iff_of_false (hnot v) (hnot w)

theorem adaptive_prefix_target (w : Fin 4) :
    openingPrefix (adaptiveOrder w) 224 = common ∪ target w := by
  ext p
  rcases p with i | ⟨j, i⟩ | i
  · rw [mem_prefix]
    change i.val < 224 ↔ Sum.inl i ∈ common ∪ target w
    simp
    omega
  · simp only [mem_prefix, Finset.mem_union, inr_not_mem_common, false_or, b_mem_target]
    change 160 + (i.val + 64 * ((Equiv.swap w 0) j).val) < 224 ↔ j = w
    constructor
    · intro h
      apply (Equiv.swap w 0).injective
      rw [Equiv.swap_apply_left]
      omega
    · rintro rfl
      rw [Equiv.swap_apply_left]
      omega
  · simp only [mem_prefix, Finset.mem_union, inr_not_mem_common, c_not_mem_target, or_self]
    change (160 + (256 + i.val) < 224) ↔ False
    exact iff_false_intro (by omega)

theorem adaptive_enough_at_219 (w : Fin 4) :
    enough w (openingPrefix (adaptiveOrder w) 219) := by
  apply enough_of_first_targets
  · rw [← adaptive_prefix_common w]
    exact prefix_mono _ (by decide)
  · intro i
    change 160 + (i.val + 64 * ((Equiv.swap w 0) w).val) < 219
    rw [Equiv.swap_apply_left]
    omega

theorem adaptive_first_stop (w : Fin 4) (k : ℕ) :
    enough w (openingPrefix (adaptiveOrder w) k) ↔ 219 ≤ k := by
  constructor
  · intro h
    exact (enough_card h).trans (by rw [card_prefix]; exact min_le_left ..)
  · exact fun h => enough_mono (adaptive_enough_at_219 w) (prefix_mono _ h)

theorem adaptive_grid_enough (w : Fin 4) :
    enough w (openingPrefix (adaptiveOrder w) 224) := by
  rw [adaptive_prefix_target]
  refine ⟨Finset.subset_union_left, ?_⟩
  rw [Finset.inter_eq_right.mpr Finset.subset_union_right, card_target]
  decide

theorem adaptive_first_grid_stop (w : Fin 4) {k : ℕ} (hk : onGrid k) :
    enough w (openingPrefix (adaptiveOrder w) k) ↔ 224 ≤ k := by
  constructor
  · intro h
    have hcard : (openingPrefix (adaptiveOrder w) k).card = k := by
      rw [card_prefix, min_eq_left hk.1]
    exact hcard ▸ enough_grid_card h (hcard.symm ▸ hk)
  · intro h
    exact enough_mono (adaptive_grid_enough w) (prefix_mono _ h)

/-- If every initial ranking puts C ahead of B, switching cannot bypass C. -/
theorem switching_lower {ListId : Type*} [Fintype ListId] {orders : ListId → PageOrder}
    {w : Fin 4} {S : Finset PageId}
    (hbefore : ∀ i p q, p ∈ decoys → q ∈ target w → orders i p < orders i q)
    (hS : Reachable orders S) (hpass : enough w S) : 315 ≤ S.card := by
  have hpos : 0 < (S ∩ target w).card := lt_of_lt_of_le (by decide) hpass.2
  obtain ⟨q, hq⟩ := Finset.card_pos.mp hpos
  have hmem := Finset.mem_inter.mp hq
  obtain ⟨i, hi⟩ := hS.predecessors hmem.1
  have hc : decoys ⊆ S := fun p hp => hi ((mem_prefix ..).mpr (hbefore i p q hp hmem.2))
  let used := (common ∪ decoys) ∪ (S ∩ target w)
  have hsub : used ⊆ S :=
    Finset.union_subset (Finset.union_subset hpass.1 hc) Finset.inter_subset_left
  have hdis : Disjoint (common ∪ decoys) (S ∩ target w) :=
    (Disjoint.sup_left (disjoint_common_target w) (disjoint_decoys_target w)).mono_right
      Finset.inter_subset_right
  have hcard : used.card = 160 + 96 + (S ∩ target w).card := by
    rw [show used = _ from rfl, Finset.card_union_of_disjoint hdis,
      Finset.card_union_of_disjoint disjoint_common_decoys, card_common, card_decoys]
  have hle := Finset.card_le_card hsub
  have hmin := hpass.2
  omega

end KVReads.RefineKV.Switching
