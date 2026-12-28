module

public import LossGate.GlobalTopTwo

/-! Build a capped global plan one binary row at a time. The width in
    the packed key is the width of the final mask at every prefix. -/

@[expose] public section

namespace LossGate.Global

def State.add (x offset : State) : State := ⟨x.cost + offset.cost, x.key + offset.key⟩

/-- Any common completion adds the same two numbers to all three states. -/
theorem coveredCompletion {xs : List State} {s : State} (h : Covered xs s) (offset : State) :
    Covered (xs.map (fun x => x.add offset)) (s.add offset) := by
  rcases h with mem | ⟨u, hu, v, hv, uv, vs, uc, vc⟩
  · exact Or.inl (List.mem_map.mpr ⟨s, mem, rfl⟩)
  · exact Or.inr ⟨u.add offset, List.mem_map.mpr ⟨u, hu, rfl⟩,
      v.add offset, List.mem_map.mpr ⟨v, hv, rfl⟩,
      Nat.add_lt_add_right uv _, Nat.add_lt_add_right vs _,
      Nat.add_le_add_right uc _, Nat.add_le_add_right vc _⟩

def stateOf (c : Truth) (width i m : Nat) : State :=
  let value := total c i m
  ⟨value.cost, pack width value.price m⟩

def offset (c : Truth) (width i : Nat) (b : Bool) : State :=
  ⟨(c i b).cost, pack width (c i b).price (bit i b)⟩

theorem stateStep (c : Truth) (width : Nat) {i m : Nat} (b : Bool) (hm : m < 2^i) :
    stateOf c width (i+1) (bit i b + m) = (stateOf c width i m).add (offset c width i b) := by
  simp only [stateOf, totalStep c b hm, pack, Loss.add, State.add, offset, Nat.add_mul]
  congr 1 <;> omega

def expand (c : Truth) (width i : Nat) (xs : List State) : List State :=
  xs.flatMap (fun x => [x.add (offset c width i false), x.add (offset c width i true)])

private theorem expandHalves (c : Truth) (n i : Nat) (xs : List State) :
    (expand c n i xs).Perm (xs.map (fun x => x.add (offset c n i false)) ++
      xs.map (fun x => x.add (offset c n i true))) := by
  induction xs with
  | nil => simp [expand]
  | cons x xs ih =>
    simp only [expand, List.flatMap_cons, List.cons_append, List.nil_append, List.map_cons] at ih ⊢
    exact .cons _ ((List.Perm.cons _ ih).trans List.perm_middle.symm)

private theorem expandMem {c : Truth} {n i : Nat} {xs : List State} {s : State} :
    s ∈ expand c n i xs ↔ ∃ x ∈ xs, ∃ b, x.add (offset c n i b) = s := by
  rw [(expandHalves c n i xs).mem_iff, List.mem_append]
  constructor
  · rintro (hx | hx) <;> obtain ⟨x, hm, eq⟩ := List.mem_map.mp hx
    · exact ⟨x, hm, false, eq⟩
    · exact ⟨x, hm, true, eq⟩
  · rintro ⟨x, hx, b, rfl⟩
    cases b
    · exact Or.inl (List.mem_map.mpr ⟨x, hx, rfl⟩)
    · exact Or.inr (List.mem_map.mpr ⟨x, hx, rfl⟩)

structure Invariant (c : Truth) (width i : Nat) (xs : List State) : Prop where
  represents : ∀ s ∈ xs, ∃ m < 2^i, s = stateOf c width i m
  different : Different xs
  sorted : CostSorted xs
  covers : ∀ m < 2^i, Covered xs (stateOf c width i m)

private theorem extendResidue (c : Truth) {n i m : Nat} (hi : i+1 ≤ n)
    (b : Bool) (hm : m < 2^i) :
    ((stateOf c n i m).add (offset c n i b)).key % 2^n = bit i b + m := by
  rw [← stateStep c n b hm]
  exact unpack (Nat.lt_of_lt_of_le (joinMask b hm) (Nat.pow_le_pow_right (by decide) hi))

/-- Within either half every key receives the same increment. Across halves
    the newly appended mask bit differs, as seen by decoding the low bits. -/
private theorem expandDifferent {c : Truth} {n i : Nat} {xs : List State}
    (prev : Invariant c n i xs) (hi : i+1 ≤ n) : Different (expand c n i xs) := by
  have half (z : State) : Different (xs.map (fun x => x.add z)) :=
    List.pairwise_map.mpr (prev.different.imp (by
      intro x y h; simp [State.add]; exact h))
  apply ((expandHalves c n i xs).pairwise_iff (R := fun x y => x.key ≠ y.key)
    (fun h => Ne.symm h)).mpr
  refine List.pairwise_append.mpr ⟨half _, half _, ?_⟩
  intro x hx y hy eq
  obtain ⟨u, hu, rfl⟩ := List.mem_map.mp hx
  obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hy
  obtain ⟨a, ha, rfl⟩ := prev.represents u hu
  obtain ⟨b, hb, rfl⟩ := prev.represents v hv
  have both := congrArg (fun key => key % 2^n) eq
  change _ % 2^n = _ % 2^n at both
  rw [extendResidue c hi false ha, extendResidue c hi true hb] at both
  simp [bit] at both
  omega

theorem Invariant.step {c : Truth} {n i : Nat} {xs : List State}
    (prev : Invariant c n i xs) (hi : i+1 ≤ n) :
    Invariant c n (i+1) (compress (expand c n i xs)) := by
  have unique := expandDifferent prev hi
  refine ⟨?_, compressDifferent unique, compressSorted _, ?_⟩
  · intro s hs
    obtain ⟨x, hx, b, rfl⟩ := expandMem.mp (compressSub hs)
    obtain ⟨m, hm, rfl⟩ := prev.represents x hx
    exact ⟨_, joinMask b hm, (stateStep c n b hm).symm⟩
  · intro m hm
    obtain ⟨b, k, hk, rfl⟩ := splitMask hm
    rw [stateStep c n b hk]
    have h := coveredCompletion (prev.covers k hk) (offset c n i b)
    have placed : Covered (expand c n i xs) ((stateOf c n i k).add (offset c n i b)) := by
      apply h.mono
      intro y hy
      obtain ⟨x, hx, eq⟩ := List.mem_map.mp hy
      exact expandMem.mpr ⟨x, hx, b, eq⟩
    exact placed.trans (fun _ hs => compressCovers unique hs)

structure Plan (width : Nat) where
  states : List State
  expanded : Nat
  radius : Loss

/-- The study checks the work and resident bounds before expanding a row. -/
def plan (r : Cells) (width work memory : Nat) : Nat → Option (Plan width)
  | 0 => some ⟨[⟨0,0⟩], 0, ⟨0,0⟩⟩
  | i+1 =>
    match plan r width work memory i with
    | none => none
    | some p =>
      let used := p.expanded + 2*p.states.length
      if used ≤ work ∧ 5*p.states.length ≤ memory then
        some ⟨compress (expand (centers r) width i p.states), used, (rowRadius r i).add p.radius⟩
      else none

theorem planInvariant {r : Cells} {n i work memory : Nat} {p : Plan n}
    (hi : i ≤ n) (built : plan r n work memory i = some p) :
    Invariant (centers r) n i p.states ∧ p.radius = allowance r i := by
  induction i generalizing p with
  | zero =>
    simp [plan] at built
    subst p
    refine ⟨⟨?_, by simp [Different], by simp [CostSorted], ?_⟩, rfl⟩
    · intro s hs
      simpa [stateOf, total, pack] using hs
    · intro m hm
      have eq : m = 0 := by simpa using hm
      subst m
      exact Or.inl (by simp [stateOf, total, pack])
  | succ i ih =>
    cases old : plan r n work memory i with
    | none => simp [plan, old] at built
    | some prev =>
      simp only [plan, old] at built
      split at built
      · cases built
        obtain ⟨prior, radius⟩ := ih (by omega) old
        exact ⟨prior.step hi, by simp [allowance, radius]⟩
      · contradiction

theorem capacityAbstains {r : Cells} {n work memory i : Nat} {prev : Plan n}
    (built : plan r n work memory i = some prev)
    (over : work < prev.expanded + 2*prev.states.length ∨ memory < 5*prev.states.length) :
    plan r n work memory (i+1) = none := by
  have denied : ¬(prev.expanded + 2*prev.states.length ≤ work ∧
      5*prev.states.length ≤ memory) := by omega
  simp [plan, built, denied]

end LossGate.Global
