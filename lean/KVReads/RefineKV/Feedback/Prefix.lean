module

public import KVReads.RefineKV.Feedback.Layout
public import Mathlib.Algebra.BigOperators.Group.Finset.Defs
public import Mathlib.Data.Fin.Tuple.Sort
public import Mathlib.Logic.Equiv.Fin.Basic
import Mathlib.Tactic

/-!
# Opening counts for a common order

A permutation gives the position of each page, starting at zero. The stopping
count may depend on the cache, even when all four use the same permutation.
-/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

abbrev PageOrder := PageId ≃ Fin 512

def openingPrefix (order : PageOrder) (k : ℕ) : Finset PageId :=
  Finset.univ.filter fun p => (order p).val < k

@[simp] theorem mem_openingPrefix (order : PageOrder) (k : ℕ) (p : PageId) :
    p ∈ openingPrefix order k ↔ (order p).val < k := by
  simp [openingPrefix]

theorem openingPrefix_mono (order : PageOrder) : Monotone (openingPrefix order) := by
  intro a b hab p hp
  exact (mem_openingPrefix ..).2 (((mem_openingPrefix ..).1 hp).trans_le hab)

theorem card_openingPrefix (order : PageOrder) (k : ℕ) :
    (openingPrefix order k).card = min k 512 := by
  refine Finset.card_eq_of_bijective
    (fun i hi => order.symm ⟨i, (lt_min_iff.mp hi).2⟩) ?_ ?_ ?_
  · intro p hp
    exact ⟨(order p).val, lt_min ((mem_openingPrefix ..).1 hp) (order p).isLt,
      order.symm_apply_apply p⟩
  · intro i hi
    simpa using (lt_min_iff.mp hi).1
  · intro i j hi hj he
    exact congrArg Fin.val (order.symm.injective he)

/-- The initial check and the 32 checkpoints for 512 pages. -/
def onGrid (k : ℕ) : Prop := k ≤ 512 ∧ 16 ∣ k

theorem onGrid_iff (k : ℕ) : onGrid k ↔ ∃ i ≤ 32, k = 16 * i := by
  constructor
  · rintro ⟨hk, i, rfl⟩
    exact ⟨i, by omega, rfl⟩
  · rintro ⟨i, hi, rfl⟩
    exact ⟨by omega, ⟨i, rfl⟩⟩

theorem enough_mono {w : Fin 4} {S T : Finset PageId}
    (h : enough w S) (hst : S ⊆ T) : enough w T :=
  ⟨h.1.trans hst, h.2.trans (Finset.card_le_card (Finset.inter_subset_inter hst le_rfl))⟩

/-- Count the common block once and the disjoint target contributions separately. -/
theorem enough_worlds_card (W : Finset (Fin 4)) (S : Finset PageId) (hne : W.Nonempty)
    (h : ∀ w ∈ W, enough w S) : 256 + 57 * W.card ≤ S.card := by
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
    256 + 57 * W.card = common.card + ∑ _w ∈ W, 57 := by simp [card_common, Nat.mul_comm]
    _ ≤ common.card + ∑ v ∈ W, (opened v).card :=
      Nat.add_le_add_left (Finset.sum_le_sum fun v hv => (h v hv).2) _
    _ = (common ∪ W.biUnion opened).card := by
      rw [Finset.card_union_of_disjoint hd, Finset.card_biUnion hp]
    _ ≤ S.card := Finset.card_le_card hsub

theorem enough_card {w : Fin 4} {S : Finset PageId} (h : enough w S) : 313 ≤ S.card := by
  simpa using enough_worlds_card {w} S (by simp) (by simpa using h)

theorem enough_grid_card {w : Fin 4} {S : Finset PageId} (h : enough w S)
    (hg : onGrid S.card) : 320 ≤ S.card := by
  have := enough_card h
  have := hg.2
  omega

/-- Lower bound at rank `j.val + 1`, attained in cache `j` by `serveInTurn`. -/
def firstPass (j : Fin 4) : ℕ := 256 + 57 * (j.val + 1)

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
    exact enough_mono (h (σ i)) (openingPrefix_mono order (hs (Finset.mem_Iic.mp hi)))
  have hc := enough_worlds_card W _ hne hall
  rw [hcard, card_openingPrefix] at hc
  exact hc.trans (min_le_left ..)

theorem ranked_grid_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w))
    (σ : Equiv.Perm (Fin 4)) (hs : Monotone (K ∘ σ)) (j : Fin 4) :
    gridPass j ≤ K (σ j) :=
  (gridPass_le_iff j (hg (σ j))).2 (ranked_lower order K h σ hs j)

/-- Exact uniform average of four counts or byte charges. -/
def mean (K : Fin 4 → ℕ) : ℚ := (↑(∑ w, K w) : ℚ) / 4

theorem mean_mono {K L : Fin 4 → ℕ} (h : ∀ w, K w ≤ L w) : mean K ≤ mean L := by
  unfold mean
  exact div_le_div_of_nonneg_right
    (Nat.cast_le.mpr (Finset.sum_le_sum fun w _ => h w)) (by norm_num)

theorem mean_reindex (K : Fin 4 → ℕ) (σ : Equiv.Perm (Fin 4)) :
    mean (K ∘ σ) = mean K := by
  simp only [mean, Function.comp_apply, Equiv.sum_comp]

theorem firstPass_counts :
    (firstPass 0, firstPass 1, firstPass 2, firstPass 3) = (313, 370, 427, 484) := rfl

theorem gridPass_counts :
    (gridPass 0, gridPass 1, gridPass 2, gridPass 3) = (320, 384, 432, 496) := rfl

theorem firstPass_mean : mean firstPass = 797 / 2 := by
  norm_num [mean, Fin.sum_univ_four, firstPass]

theorem gridPass_mean : mean gridPass = 408 := by
  norm_num [mean, Fin.sum_univ_four, gridPass, firstPass]

theorem fixed_mean_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) : 797 / 2 ≤ mean K := by
  rw [← firstPass_mean, ← mean_reindex K (Tuple.sort K)]
  exact mean_mono (ranked_lower order K h (Tuple.sort K) (Tuple.monotone_sort K))

theorem fixed_grid_mean_lower (order : PageOrder) (K : Fin 4 → ℕ)
    (h : ∀ w, enough w (openingPrefix order (K w))) (hg : ∀ w, onGrid (K w)) :
    408 ≤ mean K := by
  rw [← gridPass_mean, ← mean_reindex K (Tuple.sort K)]
  exact mean_mono (ranked_grid_lower order K h hg (Tuple.sort K) (Tuple.monotone_sort K))

/-! ## Orders attaining the bounds -/

/-- Positions 0 through 255 are the common pages in ID order. -/
def commonFirst (rest : Fin 4 × Fin 64 ≃ Fin 256) : PageOrder :=
  ((Equiv.refl _).sumCongr rest).trans finSumFinEquiv

theorem commonFirst_prefix (rest : Fin 4 × Fin 64 ≃ Fin 256) :
    openingPrefix (commonFirst rest) 256 = common := by
  ext p
  rcases p with i | ⟨w, i⟩
  · rw [mem_openingPrefix]
    change i.val < 256 ↔ Sum.inl i ∈ common
    simp
  · rw [mem_openingPrefix]
    change 256 + (rest (w, i)).val < 256 ↔ Sum.inr (w, i) ∈ common
    simp

/-- Split each target into 57 pages and seven more. Place the four large
pieces first, in cache order, then the four small pieces. -/
def serveInTurn : PageOrder :=
  commonFirst <| calc
    Fin 4 × Fin 64 ≃ Fin 4 × (Fin 57 ⊕ Fin 7) :=
      (Equiv.refl _).prodCongr (finSumFinEquiv (m := 57) (n := 7)).symm
    _ ≃ (Fin 4 × Fin 57) ⊕ (Fin 4 × Fin 7) := Equiv.prodSumDistrib _ _ _
    _ ≃ Fin 228 ⊕ Fin 28 := finProdFinEquiv.sumCongr finProdFinEquiv
    _ ≃ Fin 256 := finSumFinEquiv

theorem serveInTurn_position (w : Fin 4) (i : Fin 57) :
    (serveInTurn (Sum.inr (w, i.castAdd 7))).val = 256 + (i.val + 57 * w.val) := by
  simp [serveInTurn, commonFirst]
  rw [finSumFinEquiv_symm_apply_castAdd]
  rfl

theorem serveInTurn_enough (w : Fin 4) :
    enough w (openingPrefix serveInTurn (firstPass w)) := by
  constructor
  · rw [← show openingPrefix serveInTurn 256 = common from commonFirst_prefix _]
    exact openingPrefix_mono _ (by unfold firstPass; omega)
  · let page : Fin 57 → PageId := fun i => Sum.inr (w, i.castAdd 7)
    have hinj : Function.Injective page := by
      intro i j he
      apply Fin.ext
      exact congrArg (fun b : Fin 64 => b.val) (Prod.mk.inj (Sum.inr.inj he)).2
    have hsub : Finset.univ.image page ⊆
        openingPrefix serveInTurn (firstPass w) ∩ target w := by
      intro p hp
      obtain ⟨i, _, rfl⟩ := Finset.mem_image.mp hp
      rw [Finset.mem_inter, mem_openingPrefix]
      refine ⟨?_, (inr_mem_target ..).2 rfl⟩
      rw [show page i = Sum.inr (w, i.castAdd 7) from rfl, serveInTurn_position]
      unfold firstPass
      omega
    simpa [Finset.card_image_of_injective _ hinj] using Finset.card_le_card hsub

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
      · exact enough_mono h (openingPrefix_mono _ (by omega))
      · exact enough_mono (serveInTurn_enough v)
          (openingPrefix_mono _ (by unfold firstPass; omega))
    have hc := enough_worlds_card _ _ ⟨w, Finset.mem_Iic.mpr le_rfl⟩ hall
    rw [Fin.card_Iic, card_openingPrefix] at hc
    unfold firstPass at hc
    omega
  · exact fun hk => enough_mono (serveInTurn_enough w) (openingPrefix_mono _ hk)

theorem serveInTurn_grid_iff (w : Fin 4) {k : ℕ} (hg : onGrid k) :
    enough w (openingPrefix serveInTurn k) ↔ gridPass w ≤ k := by
  rw [serveInTurn_enough_iff, gridPass_le_iff w hg]

/-- After the common pages, put the target of the observed cache first.
The order of the remaining blocks is immaterial to stopping. -/
def adaptiveOrder (w : Fin 4) : PageOrder :=
  commonFirst (((Equiv.swap w 0).prodCongr (Equiv.refl _)).trans finProdFinEquiv)

theorem adaptive_prefix_common (w : Fin 4) :
    openingPrefix (adaptiveOrder w) 256 = common :=
  commonFirst_prefix _

theorem adaptive_prefix_before_refresh (v w : Fin 4) {k : ℕ} (hk : k ≤ 256) :
    openingPrefix (adaptiveOrder v) k = openingPrefix (adaptiveOrder w) k := by
  have hsub (u : Fin 4) : openingPrefix (adaptiveOrder u) k ⊆ common := by
    rw [← adaptive_prefix_common u]
    exact openingPrefix_mono _ hk
  ext p
  rcases p with i | ⟨j, i⟩
  · simp only [mem_openingPrefix]
    rfl
  · have hnot (u : Fin 4) : Sum.inr (j, i) ∉ openingPrefix (adaptiveOrder u) k :=
      fun h => inr_not_mem_common j i (hsub u h)
    exact iff_of_false (hnot v) (hnot w)

theorem adaptive_prefix_target (w : Fin 4) :
    openingPrefix (adaptiveOrder w) 320 = common ∪ target w := by
  ext p
  rcases p with i | ⟨j, i⟩
  · rw [mem_openingPrefix]
    change i.val < 320 ↔ Sum.inl i ∈ common ∪ target w
    simp
    omega
  · simp only [mem_openingPrefix, Finset.mem_union, inr_not_mem_common, false_or,
      inr_mem_target]
    change 256 + (i.val + 64 * ((Equiv.swap w 0) j).val) < 320 ↔ j = w
    constructor
    · intro h
      apply (Equiv.swap w 0).injective
      rw [Equiv.swap_apply_left]
      omega
    · rintro rfl
      rw [Equiv.swap_apply_left]
      omega

theorem adaptive_enough (w : Fin 4) :
    enough w (openingPrefix (adaptiveOrder w) 320) := by
  rw [adaptive_prefix_target]
  refine ⟨Finset.subset_union_left, ?_⟩
  rw [Finset.inter_eq_right.mpr Finset.subset_union_right, card_target]
  decide

end KVReads.RefineKV.Feedback
