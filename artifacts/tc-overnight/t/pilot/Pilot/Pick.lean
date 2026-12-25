module

public import Pilot.Samples

@[expose] public section

namespace Pilot

/-- Filter the shuffled order `w` to a stratum, then take the first `s`. -/
def picked (xs : List Nat) (s : Nat) (w : List Nat) : List Nat :=
  (w.filter (fun i => decide (i ∈ xs))).take s

/-- The same draw in population order. -/
def canonical (xs : List Nat) (s : Nat) (w : List Nat) : List Nat :=
  xs.filter (fun i => decide (i ∈ picked xs s w))

variable {xs w u : List Nat} {s : Nat}

theorem mem_canonical {i : Nat} : i ∈ canonical xs s w ↔ i ∈ picked xs s w := by
  rw [canonical, List.mem_filter, decide_eq_true_eq]
  exact ⟨And.right, fun hi =>
    ⟨of_decide_eq_true (List.mem_filter.mp (List.take_subset _ _ hi)).2, hi⟩⟩

theorem canonical_perm (hd : xs.Nodup) (hw : w.Nodup) (s : Nat) :
    (canonical xs s w).Perm (picked xs s w) := by
  have d₁ : (canonical xs s w).Nodup := hd.sublist List.filter_sublist
  have d₂ : (picked xs s w).Nodup :=
    hw.sublist ((List.take_sublist ..).trans List.filter_sublist)
  exact (List.perm_ext_iff_of_nodup d₁ d₂).mpr (fun _ => mem_canonical)

theorem canonical_sample (hd : xs.Nodup) (hw : w.Nodup) (incl : xs ⊆ w)
    (hs : s ≤ xs.length) : canonical xs s w ∈ samples xs s := by
  apply mem_samples.mpr
  refine ⟨List.filter_sublist, ?_⟩
  rw [(canonical_perm hd hw s).length_eq, picked, List.length_take]
  exact Nat.min_eq_left (Nat.le_trans hs (hd.length_le_of_subset
    (fun _ hi => List.mem_filter.mpr ⟨incl hi, decide_eq_true hi⟩)))

/-- Relabeling within the stratum commutes with taking its prefix. -/
theorem picked_map {f : Nat → Nat} (inj : Function.Injective f)
    (preserve : (xs.map f).Perm xs) (s : Nat) (w : List Nat) :
    picked xs s (w.map f) = (picked xs s w).map f := by
  rw [picked, List.filter_map, picked, List.map_take]
  congr 2
  apply List.filter_congr
  intro i _
  have equiv : f i ∈ xs ↔ i ∈ xs := by
    rw [← preserve.mem_iff (a := f i), List.mem_map]
    exact ⟨fun ⟨_, hx, eq⟩ => inj eq ▸ hx, fun hi => ⟨i, hi, rfl⟩⟩
  simp [equiv]

theorem canonical_map {f : Nat → Nat} {v : List Nat} (hd : xs.Nodup)
    (inj : Function.Injective f) (preserve : (xs.map f).Perm xs)
    (hv : v ∈ samples xs s) (eq : u.map f = v) (hu : canonical xs s w = u) :
    canonical xs s (w.map f) = v := by
  apply Eq.trans _ (recover (mem_samples.mp hv).1 hd)
  rw [canonical, picked_map inj preserve]
  apply List.filter_congr
  intro i _
  rw [← eq, ← hu]
  simp only [List.mem_map, mem_canonical]

end Pilot
