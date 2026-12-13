module

public import KVReads.Halfspace.Tree.Writer
public import Mathlib.Data.Finset.Sort

/-!
# Splitting an oversized signature class

Halves retain original row order. The two lists have no duplicates, so
conversion back to finite sets requires no quadratic duplicate-removal
pass. An odd class puts the extra row in the second half.
-/

@[expose] public section

namespace KVReads.Halfspace.Grouping

variable {n : ℕ}

/-- Include the first `⌊|s|/2⌋` original row positions. -/
def first (s : Finset (Fin n)) : Finset (Fin n) :=
  ⟨(s.sort (· ≤ ·)).take (s.card / 2),
    (s.sort_nodup _).sublist (List.take_sublist ..)⟩

def second (s : Finset (Fin n)) : Finset (Fin n) :=
  ⟨(s.sort (· ≤ ·)).drop (s.card / 2),
    (s.sort_nodup _).sublist (List.drop_sublist ..)⟩

theorem first_card (s : Finset (Fin n)) : (first s).card = s.card / 2 := by
  change ((s.sort (· ≤ ·)).take (s.card / 2)).length = _
  simp [min_eq_left (Nat.div_le_self s.card 2)]

theorem second_card (s : Finset (Fin n)) : (second s).card = s.card - s.card / 2 := by
  change ((s.sort (· ≤ ·)).drop (s.card / 2)).length = _
  simp

theorem union (s : Finset (Fin n)) : first s ∪ second s = s := by
  ext i
  rw [Finset.mem_union]
  change (i ∈ (s.sort (· ≤ ·)).take (s.card / 2) ∨
      i ∈ (s.sort (· ≤ ·)).drop (s.card / 2)) ↔ i ∈ s
  rw [← List.mem_append, List.take_append_drop, Finset.mem_sort]

theorem separate (s : Finset (Fin n)) : Disjoint (first s) (second s) := by
  apply Finset.disjoint_left.mpr
  intro i hf hs
  exact List.disjoint_take_drop (s.sort_nodup (· ≤ ·))
    (le_refl (s.card / 2)) hf hs

/-- At most two pieces for each nonempty class. -/
def pieces (m : ℕ) (s : Finset (Fin n)) : List (Finset (Fin n)) :=
  if 2 * s.card ≤ m + 1 then [s] else [first s, second s]

variable {m : ℕ} {s t : Finset (Fin n)}

theorem pieces_length (m : ℕ) (s : Finset (Fin n)) : (pieces m s).length ≤ 2 := by
  unfold pieces
  split <;> simp

theorem pieces_disjoint (m : ℕ) (s : Finset (Fin n)) :
    (pieces m s).Pairwise Disjoint := by
  unfold pieces
  split <;> simp [separate]

theorem pieces_cover {i : Fin n} :
    (∃ t ∈ pieces m s, i ∈ t) ↔ i ∈ s := by
  unfold pieces
  split
  · simp
  · simp only [List.mem_cons, List.not_mem_nil, or_false,
      exists_eq_left, exists_or, or_and_right]
    simpa only [Finset.mem_union] using
      (show i ∈ first s ∪ second s ↔ i ∈ s by rw [union])

theorem piece_subset (ht : t ∈ pieces m s) : t ⊆ s :=
  fun _ hi => pieces_cover.mp ⟨_, ht, hi⟩

theorem piece_size (ht : t ∈ pieces m s) (occupied : s.Nonempty) (small : s.card ≤ m) :
    t.Nonempty ∧ 2 * t.card ≤ m + 1 := by
  rw [← Finset.card_pos]
  have pos := Finset.card_pos.mpr occupied
  unfold pieces at ht
  split at ht
  · simp only [List.mem_singleton] at ht
    subst t
    omega
  · simp only [List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl
    · rw [first_card]; omega
    · rw [second_card]; omega

end KVReads.Halfspace.Grouping
