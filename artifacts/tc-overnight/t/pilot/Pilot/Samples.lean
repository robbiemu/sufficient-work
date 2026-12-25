module

public import Pilot.Binomial

@[expose] public section

namespace Pilot

/-- Canonical representatives for size-`s` subsets, in population order. -/
def samples : List Nat → Nat → List (List Nat)
  | _, 0 => [[]]
  | [], _+1 => []
  | i :: is, s+1 => samples is (s+1) ++ (samples is s).map (i :: ·)

@[simp] theorem samples_zero (is : List Nat) : samples is 0 = [[]] := by
  cases is <;> rfl

theorem mem_samples {u is : List Nat} {s : Nat} :
    u ∈ samples is s ↔ u.Sublist is ∧ u.length = s := by
  induction is generalizing u s with
  | nil =>
    cases s <;> cases u <;> simp [samples]
  | cons i is ih =>
    cases s with
    | zero => cases u <;> simp
    | succ s =>
      rw [samples, List.mem_append, List.mem_map, List.sublist_cons_iff]
      constructor
      · rintro (h | ⟨v, hv, rfl⟩)
        · exact ⟨Or.inl (ih.mp h).1, (ih.mp h).2⟩
        · exact ⟨Or.inr ⟨v, rfl, (ih.mp hv).1⟩, congrArg Nat.succ (ih.mp hv).2⟩
      · rintro ⟨h | ⟨v, rfl, hv⟩, hl⟩
        · exact Or.inl (ih.mpr ⟨h, hl⟩)
        · exact Or.inr ⟨v, ih.mpr ⟨hv, Nat.succ.inj hl⟩, rfl⟩

theorem samples_nodup {is : List Nat} (h : is.Nodup) (s : Nat) :
    (samples is s).Nodup := by
  induction is generalizing s with
  | nil => cases s <;> simp [samples]
  | cons i is ih =>
    obtain ⟨hi, ht⟩ := List.nodup_cons.mp h
    cases s with
    | zero => simp
    | succ s =>
      rw [samples, List.nodup_append]
      refine ⟨ih ht _, (ih ht s).map (i :: ·) ?_, ?_⟩
      · intro x y hne
        exact fun e => hne (List.cons.inj e).2
      · intro x hx y hy
        obtain ⟨v, _, rfl⟩ := List.mem_map.mp hy
        rintro rfl
        exact hi ((mem_samples.mp hx).1.subset (List.mem_cons_self ..))

/-- Set membership determines the representative uniquely. -/
theorem recover {u is : List Nat} (hu : u.Sublist is) (hd : is.Nodup) :
    is.filter (fun i => decide (i ∈ u)) = u := by
  induction hu with
  | slnil => rfl
  | @cons u is i hu ih =>
    obtain ⟨hi, ht⟩ := List.nodup_cons.mp hd
    have hn : i ∉ u := fun h => hi (hu.subset h)
    simp [hn, ih ht]
  | @cons_cons u is i _ ih =>
    obtain ⟨hi, ht⟩ := List.nodup_cons.mp hd
    rw [List.filter_cons_of_pos (by simp)]
    have eq : is.filter (fun x => decide (x ∈ i :: u)) =
        is.filter (fun x => decide (x ∈ u)) := by
      apply List.filter_congr
      intro x hx
      have ne : x ≠ i := fun e => hi (e ▸ hx)
      simp [ne]
    rw [eq, ih ht]

theorem samples_length (is : List Nat) (s : Nat) :
    (samples is s).length = choose is.length s := by
  induction is generalizing s with
  | nil => cases s <;> simp [samples]
  | cons i is ih =>
    cases s with
    | zero => simp
    | succ s => simp only [samples, List.length_append, List.length_map, List.length_cons, ih, pascal]

end Pilot
