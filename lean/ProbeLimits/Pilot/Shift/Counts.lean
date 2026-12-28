module

public import ProbeLimits.Pilot.Shift.Graph
public import ProbeLimits.Pilot.Risk.Deletion

/-! Counts for the four ways of including the chosen vertices. Adding both
keeps the total edge count. Adding exactly one gives counts whose variable
parts move from two neighborhood sizes to their union and intersection. -/

@[expose] public section

namespace ProbeLimits.Pilot.Shift

open Finset Rank Rank.Bound

variable {e : Edges} {s t : Pool} {a b : Row}

theorem exists_remainder (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b) :
    ∃ t ⊆ s, a ∉ t ∧ b ∉ t ∧ insert a (insert b t) = s := by
  refine ⟨(s.erase a).erase b, (erase_subset ..).trans (erase_subset ..), ?_, notMem_erase b (s.erase a), ?_⟩
  · exact fun h ↦ notMem_erase a s (mem_of_mem_erase h)
  · rw [insert_erase (mem_erase.mpr ⟨hab.symm, hb⟩), insert_erase ha]

private theorem outside_neighborhoods (e : Edges) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (ht : t ⊆ s) (hta : a ∉ t) (htb : b ∉ t) :
    adjacent (toward e s a b) a ∩ t = (adjacent e a ∩ t) ∪ (adjacent e b ∩ t) ∧
    adjacent (toward e s a b) b ∩ t = (adjacent e a ∩ t) ∩ (adjacent e b ∩ t) := by
  have ne {x : Row} (hx : x ∈ t) : x ≠ a ∧ x ≠ b :=
    ⟨fun h ↦ hta (h ▸ hx), fun h ↦ htb (h ▸ hx)⟩
  constructor
  · ext x
    by_cases hx : x ∈ t
    · simp only [mem_inter, mem_union, hx, and_true, first_adj ha (ht hx) hab (ne hx).1 (ne hx).2]
    · simp [hx]
  · ext x
    by_cases hx : x ∈ t
    · simp only [mem_inter, hx, and_true, second_adj hb (ht hx) hab (ne hx).1 (ne hx).2]
    · simp [hx]

private theorem inter_insert_card (u t : Pool) (hb : b ∉ t) :
    (u ∩ insert b t).card = (u ∩ t).card + (if b ∈ u then 1 else 0) := by
  by_cases h : b ∈ u
  · rw [inter_insert_of_mem h, card_insert_of_notMem (fun hm ↦ hb (mem_inter.mp hm).2)]
    simp [h]
  · simp [inter_insert_of_notMem h, h]

private theorem two_vertex_count (h : On e s) (hab : a ≠ b) (ha : a ∉ t) (hb : b ∉ t) :
    (restrict e (insert a (insert b t))).card =
      (restrict e t).card + (adjacent e a ∩ t).card + (adjacent e b ∩ t).card +
        (if b ∈ adjacent e a then 1 else 0) := by
  rw [induced_insert_card h _ (show a ∉ insert b t by simp [hab, ha]),
    induced_insert_card h _ hb, inter_insert_card _ _ hb]
  omega

/-- The union and intersection preserve the sum of the two neighborhood sizes. -/
theorem both_count (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (ht : t ⊆ s) (hta : a ∉ t) (htb : b ∉ t) :
    (restrict (toward e s a b) (insert a (insert b t))).card =
      (restrict e (insert a (insert b t))).card := by
  obtain ⟨hu, hi⟩ := outside_neighborhoods e ha hb hab ht hta htb
  rw [two_vertex_count (on_toward e s a b) hab hta htb, two_vertex_count h hab hta htb,
    restrict_outside h hta htb, hu, hi]
  simp only [pair_adj ha hb hab]
  have cards := card_union_add_card_inter (adjacent e a ∩ t) (adjacent e b ∩ t)
  omega

theorem card_toward (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b) :
    (toward e s a b).card = e.card := by
  obtain ⟨t, ht, hta, htb, restore⟩ := exists_remainder ha hb hab
  have both := both_count h ha hb hab ht hta htb
  rwa [restore, restrict_id (on_toward e s a b), restrict_id h] at both

/-- For the discrete hinge, spreading two counts with fixed sum increases their total loss. -/
private theorem hinge_union_inter (u v : Pool) (n r : ℕ) :
    (r - (n + u.card)) + (r - (n + v.card)) ≤
      (r - (n + (u ∪ v).card)) + (r - (n + (u ∩ v).card)) := by
  have same := card_union_add_card_inter u v
  have lo₁ := card_le_card (inter_subset_left (s₁ := u) (s₂ := v))
  have lo₂ := card_le_card (inter_subset_right (s₁ := u) (s₂ := v))
  omega

/-- The two samples containing exactly one of the chosen vertices share their other vertices. -/
theorem single_pair (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (ht : t ⊆ s) (hta : a ∉ t) (htb : b ∉ t) (r : ℕ) :
    (r - (restrict e (insert a t)).card) + (r - (restrict e (insert b t)).card) ≤
      (r - (restrict (toward e s a b) (insert a t)).card) +
      (r - (restrict (toward e s a b) (insert b t)).card) := by
  obtain ⟨hu, hi⟩ := outside_neighborhoods e ha hb hab ht hta htb
  rw [induced_insert_card h _ hta, induced_insert_card h _ htb,
    induced_insert_card (on_toward e s a b) _ hta, induced_insert_card (on_toward e s a b) _ htb,
    restrict_outside h hta htb, hu, hi]
  exact hinge_union_inter ..

end ProbeLimits.Pilot.Shift
