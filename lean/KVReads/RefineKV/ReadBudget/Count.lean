module

public import KVReads.RefineKV.ReadBudget.Ranked
public import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-! The sorted prefix attains the maximum over sets of a given size. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

variable {Page : Type*} [DecidableEq Page]

noncomputable def topPages (pages : Finset Page) (w : Page → ℝ) (k : ℕ) : Finset Page :=
  ((rankedPages pages w).take k).toFinset

theorem topPages_subset (pages : Finset Page) (w : Page → ℝ) (k : ℕ) :
    topPages pages w k ⊆ pages := by
  intro p hp
  have hp' : p ∈ (rankedPages pages w).take k := List.mem_toFinset.mp hp
  rw [← rankedPages_toFinset pages w, List.mem_toFinset]
  exact List.mem_of_mem_take hp'

theorem topPages_card (pages : Finset Page) (w : Page → ℝ) {k : ℕ}
    (hk : k ≤ pages.card) : (topPages pages w k).card = k := by
  rw [topPages, List.toFinset_card_of_nodup ((rankedPages_nodup pages w).take),
    List.length_take, rankedPages_length, min_eq_left hk]

/-- Any item in the prefix outranks every item omitted by it. -/
theorem topPages_dominates {pages : Finset Page} {w : Page → ℝ} {k : ℕ}
    {p q : Page} (hp : p ∈ topPages pages w k) (hq : q ∈ pages)
    (hOutside : q ∉ topPages pages w k) : w q ≤ w p := by
  let l := rankedPages pages w
  have hPair : ((l.take k) ++ l.drop k).Pairwise (fun p q => w q ≤ w p) := by
    rw [List.take_append_drop]
    exact rankedPages_pairwise pages w
  have hq' : q ∈ l := by
    rw [← List.mem_toFinset, rankedPages_toFinset]
    exact hq
  have hqDrop : q ∈ l.drop k := by
    rw [← List.take_append_drop k l, List.mem_append] at hq'
    exact hq'.resolve_left fun hh => hOutside (List.mem_toFinset.mpr hh)
  exact (List.pairwise_append.mp hPair).2.2 p (List.mem_toFinset.mp hp) q hqDrop

theorem sum_map_pages (w : Page → ℝ) (pages : List Page) (h : pages.Nodup) :
    (pages.map w).sum = ∑ p ∈ pages.toFinset, w p :=
  (List.sum_toFinset w h).symm

omit [DecidableEq Page] in
private theorem sum_le_sum_of_equal_card {A B : Finset Page} {w : Page → ℝ}
    (hCard : A.card = B.card) (hEvery : ∀ a ∈ A, ∀ b ∈ B, w a ≤ w b) :
    (∑ p ∈ A, w p) ≤ ∑ p ∈ B, w p := by
  let e := Finset.equivOfCardEq hCard
  calc
    ∑ p ∈ A, w p = ∑ p : A, w p := (Finset.sum_coe_sort A w).symm
    _ ≤ ∑ p : A, w (e p) := Finset.sum_le_sum fun p _ => hEvery p p.property (e p) (e p).property
    _ = ∑ p ∈ B, w p := (e.sum_comp fun p : B => w p).trans (Finset.sum_coe_sort B w)

/-- The `k` largest weights maximize the sum over `k` distinct pages. -/
theorem sum_le_topPages {pages chosen : Finset Page} {w : Page → ℝ} {k : ℕ}
    (hSubset : chosen ⊆ pages) (hCard : chosen.card = k) :
    (∑ p ∈ chosen, w p) ≤ ∑ p ∈ topPages pages w k, w p := by
  let top := topPages pages w k
  have hTopCard : top.card = chosen.card :=
    (topPages_card pages w (hCard ▸ Finset.card_le_card hSubset)).trans hCard.symm
  have hUnequal :
      (∑ p ∈ chosen \ top, w p) ≤ ∑ p ∈ top \ chosen, w p := by
    apply sum_le_sum_of_equal_card (Finset.card_sdiff_comm hTopCard.symm)
    intro p hp q hq
    exact topPages_dominates (Finset.mem_sdiff.mp hq).1
      (hSubset (Finset.mem_sdiff.mp hp).1) (Finset.mem_sdiff.mp hp).2
  have hChosen := Finset.sum_inter_add_sum_sdiff chosen top w
  have hTop := Finset.sum_inter_add_sum_sdiff top chosen w
  rw [Finset.inter_comm top chosen] at hTop
  linarith

end KVReads.RefineKV
