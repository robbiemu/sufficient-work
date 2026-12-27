module

public import ProbeLimits.Pilot.Hinge

/-! The two deletion branches of the uniform pilot. Conditioning on whether
the sample contains a distinguished vertex only changes the hinge threshold
by the number of that vertex's neighbors in the rest of the sample. -/

@[expose] public section

namespace ProbeLimits.Pilot

open Finset Rank Rank.Bound

variable {e : Edges} {s t : Pool} {v : Row}

private theorem induced_neighbors (hv : v ∈ t) :
    adjacent (restrict e t) v = adjacent e v ∩ t := by
  ext w
  simp only [mem_adj, Bound.restrict, mem_filter, mem_inter, hv, true_and, and_true]
  tauto

/-- Adding a vertex creates one induced edge for each neighbor already present. -/
theorem induced_insert_card (h : On e s) (t : Pool) (hv : v ∉ t) :
    (restrict e (insert v t)).card = (restrict e t).card + (adjacent e v ∩ t).card := by
  have hi := h.induced (insert v t)
  have hd := hi.delete_card v
  rw [erase_insert hv, restrict_nested (subset_insert v t)] at hd
  have degree_le : deg (restrict e (insert v t)) v ≤ (restrict e (insert v t)).card :=
    card_le_card (filter_subset ..)
  have no_loop : v ∉ adjacent e v := fun hm ↦ notMem_erase v s (h.adj_subset v hm)
  rw [← hi.adj_card v, induced_neighbors (mem_insert_self ..), inter_insert_of_notMem no_loop]
    at hd degree_le
  omega

/-- Split the sum into samples omitting the vertex and samples containing it.
For the latter, `cost k` is its degree in a sample with `k` other vertices. -/
theorem hinge_delete (h : On e s) (hv : v ∈ s) (j r : ℕ) (cost : ℕ → ℕ)
    (fixed : ∀ k u, u ∈ (s.erase v).powersetCard k → (adjacent e v ∩ u).card = cost k) :
    hinge e s j r =
      hinge (restrict e (s.erase v)) (s.erase v) j r +
      if j = 0 then 0 else hinge (restrict e (s.erase v)) (s.erase v) (j-1) (r-cost (j-1)) := by
  cases j with
  | zero => simp [hinge, Bound.restrict]
  | succ k =>
    have split_sum := sum_choices (notMem_erase v s) k
      (fun u ↦ ((r - (restrict e u).card : ℕ) : ℚ))
    rw [insert_erase hv] at split_sum
    have partition : hinge e s (k+1) r =
        (∑ u ∈ (s.erase v).powersetCard (k+1), (r - (restrict e u).card)) +
        ∑ u ∈ (s.erase v).powersetCard k, (r - (restrict e (insert v u)).card) := by
      unfold hinge
      exact_mod_cast split_sum
    rw [partition]
    simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_one_sub_one, hinge]
    congr 1
    · apply sum_congr rfl
      intro u hu
      rw [restrict_nested (mem_powersetCard.mp hu).1]
    · apply sum_congr rfl
      intro u hu
      have sub := (mem_powersetCard.mp hu).1
      have out : v ∉ u := fun hm ↦ notMem_erase v s (sub hm)
      rw [restrict_nested sub, induced_insert_card h u out, fixed k u hu]
      omega

end ProbeLimits.Pilot
