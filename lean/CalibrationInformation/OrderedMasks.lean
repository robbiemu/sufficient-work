module

public import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Basic

/-! At the end of a run of equal tile weights, the mask of a given size is forced.
Removing one member gives a cheapest mask of the preceding size, including at a tie. -/

@[expose] public section

namespace CalibrationInformation

open Finset

variable {Tile A : Type*} [Fintype Tile] [LinearOrder A]

def through (w : Tile → A) (i : Tile) : Finset Tile := univ.filter fun j ↦ w j ≤ w i

@[simp] theorem mem_through {w : Tile → A} {i j : Tile} : j ∈ through w i ↔ w j ≤ w i := by
  simp [through]

variable [DecidableEq Tile] [AddCommGroup A] [IsOrderedCancelAddMonoid A]

omit [Fintype Tile] in
theorem sum_le_of_threshold (w : Tile → A) (s t : Finset Tile) (c : A)
    (hcard : s.card = t.card) (hin : ∀ j ∈ s, w j ≤ c) (hout : ∀ j ∉ s, c ≤ w j) :
    ∑ j ∈ s, w j ≤ ∑ j ∈ t, w j := by
  have lower := sum_le_card_nsmul (s \ t) w c fun j hj ↦ hin j (mem_sdiff.mp hj).1
  have upper := card_nsmul_le_sum (t \ s) w c fun j hj ↦ hout j (mem_sdiff.mp hj).2
  rw [card_sdiff_comm hcard] at lower
  rw [← sum_inter_add_sum_sdiff s t w, ← sum_inter_add_sum_sdiff t s w, inter_comm t s]
  exact add_le_add le_rfl (lower.trans upper)

theorem through_minimum (w : Tile → A) (i : Tile) (t : Finset Tile)
    (hcard : (through w i).card = t.card) :
    ∑ j ∈ through w i, w j ≤ ∑ j ∈ t, w j :=
  sum_le_of_threshold w _ t (w i) hcard
    (fun _ hj ↦ mem_through.mp hj) (fun _ hj ↦ le_of_not_ge (mt mem_through.mpr hj))

theorem erase_through_minimum (w : Tile → A) (i : Tile) (t : Finset Tile)
    (hcard : ((through w i).erase i).card = t.card) :
    ∑ j ∈ (through w i).erase i, w j ≤ ∑ j ∈ t, w j := by
  apply sum_le_of_threshold w _ t (w i) hcard
  · intro j hj
    exact mem_through.mp (mem_of_mem_erase hj)
  · intro j hj
    by_cases heq : j = i
    · simp [heq]
    · exact le_of_not_ge fun h ↦ hj (mem_erase.mpr ⟨heq, mem_through.mpr h⟩)

theorem through_unique (w : Tile → A) (i : Tile) (t : Finset Tile)
    (hcard : t.card = (through w i).card)
    (hmin : ∑ j ∈ t, w j ≤ ∑ j ∈ through w i, w j) : t = through w i := by
  let s := through w i
  change t = s
  by_contra hne
  have hdiff : (t \ s).Nonempty :=
    sdiff_nonempty.mpr fun hsub ↦ hne (eq_of_subset_of_card_le hsub hcard.ge)
  have lower := sum_le_card_nsmul (s \ t) w (w i) fun j hj ↦ mem_through.mp (mem_sdiff.mp hj).1
  have upper : (t \ s).card • w i < ∑ j ∈ t \ s, w j := by
    simpa only [sum_const] using
      (sum_lt_sum_of_nonempty hdiff fun j hj ↦
        lt_of_not_ge fun h ↦ (mem_sdiff.mp hj).2 (mem_through.mpr h))
  rw [card_sdiff_comm hcard.symm] at lower
  have hlt : ∑ j ∈ s, w j < ∑ j ∈ t, w j := by
    rw [← sum_inter_add_sum_sdiff s t w, ← sum_inter_add_sum_sdiff t s w, inter_comm t s]
    exact add_lt_add_of_le_of_lt le_rfl (lower.trans_lt upper)
  exact hlt.not_ge hmin

end CalibrationInformation
