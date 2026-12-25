module

public import Pilot.Samples

@[expose] public section

namespace Pilot

/-- A specification for uniform permutations. Prefix each possible first item
to each ordering of the remaining items. Only small replays enumerate them. -/
def prefixes (xs : List Nat) : Nat → List (List Nat)
  | 0 => [[]]
  | n+1 => xs.flatMap (fun x => (prefixes (xs.erase x) n).map (x :: ·))

def orders (xs : List Nat) : List (List Nat) := prefixes xs xs.length

variable {xs w : List Nat}

private theorem prefixes_mem {n : Nat} (hn : xs.length = n) :
    w ∈ prefixes xs n ↔ w.Perm xs := by
  induction n generalizing xs w with
  | zero =>
    have e := List.length_eq_zero_iff.mp hn
    simp [e, prefixes]
  | succ n ih =>
    rw [prefixes, List.mem_flatMap]
    constructor
    · rintro ⟨x, hx, hw⟩
      obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hw
      have hlen : (xs.erase x).length = n := by simp [List.length_erase_of_mem hx, hn]
      exact (List.Perm.cons x ((ih hlen).mp hv)).trans (List.perm_cons_erase hx).symm
    · intro hw
      cases w with
      | nil => simp [← hw.length_eq] at hn
      | cons x w =>
        have hx := hw.subset (List.mem_cons_self ..)
        have hlen : (xs.erase x).length = n := by simp [List.length_erase_of_mem hx, hn]
        have rest := (hw.trans (List.perm_cons_erase hx)).cons_inv
        exact ⟨x, hx, List.mem_map.mpr ⟨w, (ih hlen).mpr rest, rfl⟩⟩

theorem mem_orders : w ∈ orders xs ↔ w.Perm xs := prefixes_mem rfl

private theorem prefixes_unique (hd : xs.Nodup) (n : Nat) :
    (prefixes xs n).Nodup := by
  induction n generalizing xs with
  | zero => simp [prefixes]
  | succ n ih =>
    rw [prefixes, List.Nodup, List.pairwise_flatMap]
    constructor
    · intro x _
      exact (ih (hd.erase x)).map (x :: ·) (fun _ _ ne e => ne (List.cons.inj e).2)
    · apply hd.imp
      intro x y ne a ha b hb
      obtain ⟨u, _, rfl⟩ := List.mem_map.mp ha
      obtain ⟨v, _, rfl⟩ := List.mem_map.mp hb
      exact fun e => ne (List.cons.inj e).1

theorem orders_nodup (hd : xs.Nodup) : (orders xs).Nodup := prefixes_unique hd _

theorem orders_pos (xs : List Nat) : 0 < (orders xs).length :=
  List.length_pos_of_mem (mem_orders.mpr (List.Perm.refl xs))

end Pilot
