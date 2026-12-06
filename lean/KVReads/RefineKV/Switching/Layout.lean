module

public import KVReads.RefineKV.Feedback.Layout

/-! The common block, the four target blocks, and the decoys in the
initial-list switching separation. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

abbrev PageId := Fin 160 ⊕ ((Fin 4 × Fin 64) ⊕ Fin 96)

abbrev blockOf := Feedback.blockOf

def common : Finset PageId :=
  Finset.univ.map ⟨Sum.inl, fun _ _ h => Sum.inl.inj h⟩

def target (w : Fin 4) : Finset PageId :=
  Finset.univ.map
    ⟨fun i => .inr (.inl (w, i)), fun _ _ h => (Prod.mk.inj (Sum.inl.inj (Sum.inr.inj h))).2⟩

def decoys : Finset PageId :=
  Finset.univ.map ⟨fun i => .inr (.inr i), fun _ _ h => Sum.inr.inj (Sum.inr.inj h)⟩

@[simp] theorem inl_mem_common (i : Fin 160) : Sum.inl i ∈ common :=
  Finset.mem_map.mpr ⟨i, Finset.mem_univ _, rfl⟩

@[simp] theorem inr_not_mem_common (p : (Fin 4 × Fin 64) ⊕ Fin 96) :
    Sum.inr p ∉ common := by
  simp [common]

@[simp] theorem inl_not_mem_target (w : Fin 4) (i : Fin 160) :
    Sum.inl i ∉ target w := by
  simp [target]

@[simp] theorem b_mem_target (w j : Fin 4) (i : Fin 64) :
    Sum.inr (Sum.inl (j, i)) ∈ target w ↔ j = w := by
  constructor
  · intro hp
    obtain ⟨k, _, e⟩ := Finset.mem_map.mp hp
    exact (Prod.mk.inj (Sum.inl.inj (Sum.inr.inj e))).1.symm
  · rintro rfl
    exact Finset.mem_map.mpr ⟨i, Finset.mem_univ _, rfl⟩

@[simp] theorem c_not_mem_target (w : Fin 4) (i : Fin 96) :
    Sum.inr (Sum.inr i) ∉ target w := by
  intro h
  obtain ⟨j, _, e⟩ := Finset.mem_map.mp h
  change Sum.inr (Sum.inl (w, j)) = Sum.inr (Sum.inr i) at e
  cases Sum.inr.inj e

@[simp] theorem inl_not_mem_decoys (i : Fin 160) : Sum.inl i ∉ decoys := by
  simp [decoys]

@[simp] theorem b_not_mem_decoys (p : Fin 4 × Fin 64) :
    Sum.inr (Sum.inl p) ∉ decoys := by
  intro h
  obtain ⟨j, _, e⟩ := Finset.mem_map.mp h
  change Sum.inr (Sum.inr j) = Sum.inr (Sum.inl p) at e
  cases Sum.inr.inj e

@[simp] theorem c_mem_decoys (i : Fin 96) : Sum.inr (Sum.inr i) ∈ decoys :=
  Finset.mem_map.mpr ⟨i, Finset.mem_univ _, rfl⟩

@[simp] theorem card_common : common.card = 160 := by
  simp [common]

@[simp] theorem card_target (w : Fin 4) : (target w).card = 64 := by
  simp [target]

@[simp] theorem card_decoys : decoys.card = 96 := by
  simp [decoys]

@[simp] theorem pageId_card : Fintype.card PageId = 512 := by
  simp [PageId]

theorem disjoint_common_target (w : Fin 4) : Disjoint common (target w) := by
  apply Finset.disjoint_left.mpr
  rintro (p | p) hc ht
  · simp at ht
  · simp at hc

theorem disjoint_common_decoys : Disjoint common decoys := by
  apply Finset.disjoint_left.mpr
  rintro (p | p) hc hd
  · simp at hd
  · simp at hc

theorem disjoint_decoys_target (w : Fin 4) : Disjoint decoys (target w) := by
  apply Finset.disjoint_left.mpr
  rintro (p | p | p) hd ht
  · simp at hd
  · simp at hd
  · simp at ht

theorem disjoint_target_of_ne {w v : Fin 4} (hne : w ≠ v) :
    Disjoint (target w) (target v) := by
  apply Finset.disjoint_left.mpr
  rintro (p | ⟨j, i⟩ | p) hw hv
  · simp at hw
  · exact hne (((b_mem_target ..).mp hw).symm.trans ((b_mem_target ..).mp hv))
  · simp at hw

theorem exists_light (w : Fin 4) : ∃ h : Fin 6, blockOf h = w :=
  Feedback.exists_light w

def enough (w : Fin 4) (S : Finset PageId) : Prop :=
  common ⊆ S ∧ 59 ≤ (S ∩ target w).card

theorem enough_mono {w : Fin 4} {S T : Finset PageId} (h : enough w S)
    (hst : S ⊆ T) : enough w T :=
  ⟨h.1.trans hst, h.2.trans (Finset.card_le_card (Finset.inter_subset_inter hst le_rfl))⟩

end KVReads.RefineKV.Switching
