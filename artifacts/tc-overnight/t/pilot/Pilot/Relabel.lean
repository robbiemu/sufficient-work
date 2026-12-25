module

public import Pilot.Samples

@[expose] public section

namespace Pilot

private def switch (x y i : Nat) : Nat := if i = x then y else if i = y then x else i

private theorem involutive (x y i : Nat) : switch x y (switch x y i) = i := by
  by_cases xy : x = y
  · subst y
    by_cases ix : i = x <;> simp [switch, ix]
  by_cases ix : i = x
  · simp [switch, ix, Ne.symm xy]
  by_cases iy : i = y <;> simp [switch, ix, iy, Ne.symm xy]

/-- Realize a permutation of distinct ranks as an injective relabeling.
Fixing all other ranks lets us extend through a shared head. -/
private theorem realize {xs ys : List Nat} (e : xs.Perm ys) (hd : xs.Nodup) :
    ∃ f : Nat → Nat, Function.Injective f ∧ xs.map f = ys ∧ ∀ x, x ∉ xs → f x = x := by
  induction e with
  | nil => exact ⟨id, fun _ _ eq => eq, rfl, fun _ _ => rfl⟩
  | cons x _ ih =>
    obtain ⟨hx, ht⟩ := List.nodup_cons.mp hd
    obtain ⟨f, inj, maps, fix⟩ := ih ht
    exact ⟨f, inj, by rw [List.map_cons, fix _ hx, maps],
      fun i hi => fix i (fun h => hi (List.mem_cons_of_mem _ h))⟩
  | swap x y xs =>
    obtain ⟨hy, hrest⟩ := List.nodup_cons.mp hd
    have hx := (List.nodup_cons.mp hrest).1
    rw [List.mem_cons, not_or] at hy
    have unchanged : xs.map (switch x y) = xs := by
      have eq : xs.map (switch x y) = xs.map id := by
        apply List.map_inj_left.mpr
        intro i hi
        have ix : i ≠ x := fun e => hx (e ▸ hi)
        have iy : i ≠ y := fun e => hy.2 (e ▸ hi)
        simp [switch, ix, iy]
      simpa using eq
    refine ⟨switch x y, ?_, ?_, ?_⟩
    · intro i j e
      rw [← involutive x y i, e, involutive]
    · rw [List.map_cons, List.map_cons, unchanged]
      simp [switch, hy.1]
    · intro i hi
      simp only [List.mem_cons, not_or] at hi
      simp [switch, hi.1, hi.2.1]
  | trans e _ ih₁ ih₂ =>
    obtain ⟨f, inj₁, maps₁, fix₁⟩ := ih₁ hd
    obtain ⟨g, inj₂, maps₂, fix₂⟩ := ih₂ (e.nodup hd)
    refine ⟨g ∘ f, fun _ _ eq => inj₁ (inj₂ eq), ?_, ?_⟩
    · rw [← List.map_map, maps₁, maps₂]
    · intro i hi
      rw [Function.comp_apply, fix₁ i hi, fix₂ i (fun h => hi (e.symm.subset h))]

private def front (xs u : List Nat) : List Nat :=
  u ++ xs.filter (fun i => !decide (i ∈ u))

private theorem front_perm {xs u : List Nat} {s : Nat} (hd : xs.Nodup)
    (hu : u ∈ samples xs s) : (front xs u).Perm xs := by
  have h := List.filter_append_perm (fun i => decide (i ∈ u)) xs
  rw [recover (mem_samples.mp hu).1 hd] at h
  exact h

private theorem split_front {xs u v : List Nat} {f : Nat → Nat} {s : Nat} (hd : xs.Nodup)
    (hu : u ∈ samples xs s) (hv : v ∈ samples xs s)
    (eq : (front xs u).map f = front xs v) : (xs.map f).Perm xs ∧ u.map f = v := by
  constructor
  · have h := (front_perm hd hu).symm.map f
    rw [eq] at h
    exact h.trans (front_perm hd hv)
  · rw [front, List.map_append, front] at eq
    exact List.append_inj_left eq
      (by rw [List.length_map, (mem_samples.mp hu).2, (mem_samples.mp hv).2])

/-- Any prescribed pair of subsets can be sent to any other pair of the
same sizes by a single relabeling that preserves both populations. -/
theorem relabel {is os u v a b : List Nat} {s t : Nat} (hd : (is ++ os).Nodup)
    (hu : u ∈ samples is s) (hv : v ∈ samples os t)
    (ha : a ∈ samples is s) (hb : b ∈ samples os t) :
    ∃ f : Nat → Nat, Function.Injective f ∧
      ((is.map f).Perm is ∧ u.map f = a) ∧ ((os.map f).Perm os ∧ v.map f = b) := by
  obtain ⟨di, do', _⟩ := List.nodup_append.mp hd
  have src := (front_perm di hu).append (front_perm do' hv)
  have dst := (front_perm di ha).append (front_perm do' hb)
  obtain ⟨f, inj, maps, _⟩ := realize (src.trans dst.symm) (src.symm.nodup hd)
  rw [List.map_append] at maps
  obtain ⟨left, right⟩ := List.append_inj maps
    (by rw [List.length_map, (front_perm di hu).length_eq, (front_perm di ha).length_eq])
  exact ⟨f, inj, split_front di hu ha left, split_front do' hv hb right⟩

end Pilot
