module

public import Pilot.Panel

@[expose] public section

namespace Pilot

/-- Retained insiders followed by missed insiders, in full-rank coordinates. -/
def worstIn (k h : Nat) : List Nat := List.range' 0 (k-h) ++ List.range' k h

/-- Winning outsiders followed by all remaining outsiders. -/
def worstOut (k m h : Nat) : List Nat :=
  List.range' (k-h) h ++ List.range' (k+h) (m-h)

variable {k m h : Nat}

private theorem exchange (a b c d : List Nat) :
    ((a ++ c) ++ (b ++ d)).Perm ((a ++ b) ++ (c ++ d)) := by
  have e : (c ++ b).Perm (b ++ c) := List.perm_append_comm
  simpa only [List.append_assoc] using (e.append_left a).append_right d

theorem worst_panel (hk : h ≤ k) (hm : h ≤ m) :
    Panel k m (worstIn k h) (worstOut k m h) := by
  constructor
  · simp [worstIn, Nat.sub_add_cancel hk]
  · simp [worstOut, Nat.add_sub_of_le hm]
  · apply (exchange ..).trans
    have top : List.range' 0 (k-h) ++ List.range' (k-h) h = List.range' 0 k := by
      simpa [Nat.sub_add_cancel hk] using
        (List.range'_append_1 (s := 0) (m := k-h) (n := h))
    rw [top, List.range'_append_1, Nat.add_sub_of_le hm, List.range_eq_range']
    have both := List.range'_append_1 (s := 0) (m := k) (n := m)
    rw [Nat.zero_add] at both
    rw [both]
  · refine List.pairwise_append.mpr ⟨List.pairwise_lt_range' _,
      List.pairwise_lt_range' _, ?_⟩
    simp only [List.mem_range'_1]
    omega

theorem worst_misses (k h : Nat) : misses k (worstIn k h) = h := by
  rw [misses, worstIn, List.countP_append]
  rw [List.countP_eq_zero.mpr (by simp [List.mem_range'_1, missed]; omega),
    List.countP_eq_length.mpr (by simp [List.mem_range'_1, missed]; omega)]
  simp

theorem worst_cross (hk : h ≤ k) (m : Nat) :
    ∀ i ∈ worstIn k h, ∀ o ∈ worstOut k m h, o < i ↔ missed k i ∧ winner k o := by
  simp only [worstIn, worstOut, List.mem_append, List.mem_range'_1, missed, winner,
    decide_eq_true_eq]
  omega

end Pilot
