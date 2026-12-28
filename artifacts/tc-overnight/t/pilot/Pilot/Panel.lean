module

public import Pilot.Samples

@[expose] public section

namespace Pilot

/-- Each ID is represented by its zero-based position in the fixed full order,
including tie priority. Smaller ranks win. Insiders retain head order.
Outsiders are listed in increasing full rank. -/
structure Panel (k m : Nat) (is os : List Nat) : Prop where
  insiders : is.length = k
  outsiders : os.length = m
  ranks : (is ++ os).Perm (List.range (k+m))
  sorted : os.Pairwise (· < ·)

def byRank (rs : List Nat) : List Nat := rs.mergeSort (fun x y => decide (x ≤ y))

/-- Start from an arbitrary head permutation of the full ranks. -/
theorem panel_of_order {rs : List Nat} {k m : Nat}
    (hr : rs.Perm (List.range (k+m))) : Panel k m (rs.take k) (byRank (rs.drop k)) := by
  have len := hr.length_eq.trans List.length_range
  have perm : (byRank (rs.drop k)).Perm (rs.drop k) := List.mergeSort_perm ..
  refine ⟨by rw [List.length_take, len, Nat.min_eq_left (Nat.le_add_right ..)],
    by rw [perm.length_eq, List.length_drop, len, Nat.add_sub_cancel_left], ?_, ?_⟩
  · apply (perm.append_left (rs.take k)).trans
    rw [List.take_append_drop]
    exact hr
  · have nd := perm.symm.nodup ((hr.symm.nodup List.nodup_range).sublist (List.drop_sublist k rs))
    have ord := List.pairwise_mergeSort (le := fun x y : Nat => decide (x ≤ y))
      (by simp only [decide_eq_true_eq]; exact fun _ _ _ => Nat.le_trans)
      (by simp only [Bool.or_eq_true, decide_eq_true_eq]; exact Nat.le_total) (rs.drop k)
    exact (ord.and nd).imp (fun h => Nat.lt_of_le_of_ne (of_decide_eq_true h.1) h.2)

variable {k m h : Nat} {is os : List Nat}

/-- Every represented panel comes from a head permutation. -/
theorem Panel.to_order (P : Panel k m is os) :
    ∃ rs : List Nat, rs.Perm (List.range (k+m)) ∧ rs.take k = is ∧ byRank (rs.drop k) = os := by
  refine ⟨is ++ os, P.ranks, ?_, ?_⟩
  · rw [← P.insiders, List.take_left]
  · rw [← P.insiders, List.drop_left]
    exact List.mergeSort_of_pairwise (P.sorted.imp (fun h => decide_eq_true (Nat.le_of_lt h)))

def winner (k rank : Nat) : Bool := decide (rank < k)

def missed (k rank : Nat) : Bool := decide (k ≤ rank)

def misses (k : Nat) (is : List Nat) : Nat := is.countP (missed k)

private theorem top_size (k m : Nat) :
    (List.range (k+m)).countP (winner k) = k := by
  rw [List.range_eq_range', ← List.range'_append_1, Nat.zero_add, List.countP_append]
  rw [List.countP_eq_length.mpr (by simp [List.mem_range'_1, winner]),
    List.countP_eq_zero.mpr (by simp [List.mem_range'_1, winner]; omega)]
  simp

theorem Panel.balance (P : Panel k m is os) :
    os.countP (winner k) = misses k is := by
  have ranks := P.ranks.countP_eq (winner k)
  rw [List.countP_append, top_size] at ranks
  have inside := List.length_eq_countP_add_countP (l := is) (winner k)
  rw [P.insiders] at inside
  have eq : (fun a => decide (¬winner k a)) = missed k := by
    funext a
    simp [winner, missed, Nat.not_lt]
  rw [eq] at inside
  exact Nat.add_left_cancel (ranks.trans inside)

/-- Select exactly `h` eligible ranks without any dependence on the draw. -/
theorem mark {p : Nat → Bool} (hd : is.Nodup) (he : h ≤ is.countP p) :
    ∃ q : Nat → Bool, is.countP q = h ∧ ∀ i, q i → p i := by
  let marked := (is.filter p).take h
  refine ⟨fun i => decide (i ∈ marked), ?_, ?_⟩
  · have sub : marked.Sublist is := (List.take_sublist ..).trans List.filter_sublist
    rw [List.countP_eq_length_filter, recover sub hd]
    exact List.length_take.trans (Nat.min_eq_left (by rwa [← List.countP_eq_length_filter]))
  · intro i hi
    exact (List.mem_filter.mp (List.take_subset _ _ (of_decide_eq_true hi))).2

end Pilot
