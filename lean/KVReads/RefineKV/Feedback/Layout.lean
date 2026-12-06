module

public import Mathlib.Data.Fintype.Sum
public import Mathlib.Data.Fintype.Prod
public import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-! The common block and the four target blocks of the BF16 quartet. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

abbrev PageId := Fin 256 ⊕ (Fin 4 × Fin 64)

def blockOf (h : Fin 6) : Fin 4 :=
  ⟨h.val % 4, Nat.mod_lt _ (by decide)⟩

def common : Finset PageId :=
  Finset.univ.map ⟨Sum.inl, fun _ _ e ↦ Sum.inl.inj e⟩

def target (w : Fin 4) : Finset PageId :=
  Finset.univ.map ⟨fun i ↦ Sum.inr (w, i), fun _ _ e ↦ (Prod.mk.inj (Sum.inr.inj e)).2⟩

@[simp] theorem inl_mem_common (i : Fin 256) : Sum.inl i ∈ common :=
  Finset.mem_map.mpr ⟨i, Finset.mem_univ _, rfl⟩

@[simp] theorem inr_not_mem_common (j : Fin 4) (i : Fin 64) : Sum.inr (j, i) ∉ common := by
  simp [common]

@[simp] theorem inl_not_mem_target (w : Fin 4) (i : Fin 256) : Sum.inl i ∉ target w := by
  simp [target]

@[simp] theorem inr_mem_target (w j : Fin 4) (i : Fin 64) :
    Sum.inr (j, i) ∈ target w ↔ j = w := by
  constructor
  · intro hp
    obtain ⟨k, _, e⟩ := Finset.mem_map.mp hp
    change Sum.inr (w, k) = Sum.inr (j, i) at e
    exact (Prod.mk.inj (Sum.inr.inj e)).1.symm
  · rintro rfl
    exact Finset.mem_map.mpr ⟨i, Finset.mem_univ _, rfl⟩

@[simp] theorem card_common : common.card = 256 := by
  simp [common]

@[simp] theorem card_target (w : Fin 4) : (target w).card = 64 := by
  simp [target]

@[simp] theorem pageId_card : Fintype.card PageId = 512 := by
  simp [PageId]

theorem disjoint_common_target (w : Fin 4) : Disjoint common (target w) := by
  apply Finset.disjoint_left.mpr
  intro p hp hq
  cases p with
  | inl i => exact inl_not_mem_target w i hq
  | inr ji => exact inr_not_mem_common ji.1 ji.2 hp

theorem disjoint_target_of_ne {w v : Fin 4} (h : w ≠ v) : Disjoint (target w) (target v) := by
  apply Finset.disjoint_left.mpr
  intro p hp hq
  cases p with
  | inl i => exact inl_not_mem_target w i hp
  | inr ji =>
      exact h (((inr_mem_target w ji.1 ji.2).mp hp).symm.trans
        ((inr_mem_target v ji.1 ji.2).mp hq))

theorem exists_light (w : Fin 4) : ∃ h : Fin 6, blockOf h = w := by
  refine ⟨⟨w.val, w.isLt.trans (by decide)⟩, ?_⟩
  apply Fin.ext
  exact Nat.mod_eq_of_lt w.isLt

/-- The open-set condition characterized by the original certificate in the quartet. -/
def enough (w : Fin 4) (S : Finset PageId) : Prop :=
  common ⊆ S ∧ 57 ≤ (S ∩ target w).card

end KVReads.RefineKV.Feedback
