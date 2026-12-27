module

public import LossGate.GlobalPlan

/-! Merge two translated staircases. In cost order, with cheaper keys
first at an equal cost, retain only strict improvements of the packed key. -/

@[expose] public section

namespace LossGate.Priced

open Global (State sortLE)

abbrev Dominates (x y : State) : Prop := x.cost ≤ y.cost ∧ x.key ≤ y.key

theorem domTrans {x y z : State} (h : Dominates x y) (g : Dominates y z) : Dominates x z :=
  ⟨Nat.le_trans h.1 g.1, Nat.le_trans h.2 g.2⟩

theorem domAdd {x y z w : State} (h : Dominates x y) (g : Dominates z w) :
    Dominates (x.add z) (y.add w) :=
  ⟨Nat.add_le_add h.1 g.1, Nat.add_le_add h.2 g.2⟩

abbrev Covers (xs : List State) (s : State) := ∃ x ∈ xs, Dominates x s

def Staircase (xs : List State) : Prop :=
  xs.Pairwise (fun x y => x.cost < y.cost ∧ y.key < x.key)

def improves (last : Option Nat) (key : Nat) : Bool := last.all (key < ·)

def prune (last : Option Nat) : List State → List State
  | [] => []
  | x :: xs =>
    if improves last x.key then x :: prune (some x.key) xs else prune last xs

private theorem pruneSub (last : Option Nat) (xs : List State) : (prune last xs).Sublist xs := by
  induction xs generalizing last with
  | nil => exact .slnil
  | cons x xs ih =>
    simp only [prune]
    split
    · exact (ih _).cons_cons _
    · exact (ih _).cons _

private theorem below {xs : List State} {k : Nat} {x : State}
    (hx : x ∈ prune (some k) xs) : x.key < k := by
  induction xs generalizing k with
  | nil => simp [prune] at hx
  | cons y ys ih =>
    simp only [prune] at hx
    split at hx
    · rename_i keep
      have lower : y.key < k := of_decide_eq_true keep
      rcases List.mem_cons.mp hx with rfl | rest
      · exact lower
      · exact Nat.lt_trans (ih rest) lower
    · exact ih hx

private theorem pruneStair {xs : List State} (sorted : xs.Pairwise (fun x y => sortLE x y = true)) (last : Option Nat) :
    Staircase (prune last xs) := by
  induction xs generalizing last with
  | nil => simp [Staircase, prune]
  | cons x xs ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp sorted
    simp only [prune]
    split
    · refine List.pairwise_cons.mpr ⟨?_, ih tail _⟩
      intro y hy
      have order := of_decide_eq_true (head y ((pruneSub _ _).subset hy))
      have lower := below hy
      exact ⟨by omega, lower⟩
    · exact ih tail _

/-- Every input that improves the initial bound has a retained witness. -/
private theorem pruneCover {xs : List State} (sorted : xs.Pairwise (fun x y => sortLE x y = true)) (last : Option Nat)
    {s : State} (hs : s ∈ xs) (want : improves last s.key) : Covers (prune last xs) s := by
  induction xs generalizing last with
  | nil => simp at hs
  | cons x xs ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp sorted
    simp only [prune]
    split
    · rcases List.mem_cons.mp hs with rfl | mem
      · exact ⟨s, by simp, Nat.le_refl _, Nat.le_refl _⟩
      · by_cases better : s.key < x.key
        · obtain ⟨y, hy, h⟩ := ih tail (some x.key) mem (decide_eq_true better)
          exact ⟨y, List.mem_cons_of_mem _ hy, h⟩
        · have order := of_decide_eq_true (head s mem)
          exact ⟨x, by simp, by omega, by omega⟩
    · rename_i skip
      rcases List.mem_cons.mp hs with rfl | mem
      · contradiction
      · exact ih tail last mem want

/-- The cheaper-cost reference pays this key premium. Flipping incurs the
extra cost and removes the premium. Fixed row contributions are paid once. -/
structure Move where
  cost : Nat
  gain : Nat
  deriving Repr, DecidableEq

def Move.choice (m : Move) (flip : Bool) : State :=
  if flip then ⟨m.cost, 0⟩ else ⟨0, m.gain⟩

def candidates (m : Move) (xs : List State) : List State :=
  (xs.map (·.add (m.choice false))).merge (xs.map (·.add (m.choice true))) sortLE

def transition (m : Move) (xs : List State) : List State := prune none (candidates m xs)

private theorem candidatesMem {s : State} {m : Move} {xs : List State} :
    s ∈ candidates m xs ↔ ∃ x ∈ xs, ∃ b, s = x.add (m.choice b) := by
  simp only [candidates, List.mem_merge, List.mem_map]
  constructor
  · rintro (⟨x, hx, rfl⟩ | ⟨x, hx, rfl⟩)
    · exact ⟨x, hx, false, rfl⟩
    · exact ⟨x, hx, true, rfl⟩
  · rintro ⟨x, hx, b, rfl⟩
    cases b
    · exact Or.inl ⟨x, hx, rfl⟩
    · exact Or.inr ⟨x, hx, rfl⟩

private theorem candidatesSorted {xs : List State} (stairs : Staircase xs) (m : Move) :
    (candidates m xs).Pairwise (fun x y => sortLE x y = true) := by
  have sorted (offset : State) : (xs.map (·.add offset)).Pairwise (fun x y => sortLE x y = true) := by
    apply List.pairwise_map.mpr
    exact stairs.imp (by
      intro x y xy
      apply decide_eq_true
      exact Or.inl (Nat.add_lt_add_right xy.1 _))
  exact List.pairwise_merge (by intro x y z; simp [sortLE]; omega)
    (by intro x y; simp [sortLE]; omega) _ _ (sorted _) (sorted _)

theorem transitionStair {xs : List State} (stairs : Staircase xs) (m : Move) :
    Staircase (transition m xs) := pruneStair (candidatesSorted stairs m) none

theorem transitionMem {m : Move} {xs : List State} {s : State} (hs : s ∈ transition m xs) :
    ∃ x ∈ xs, ∃ b, s = x.add (m.choice b) :=
  candidatesMem.mp ((pruneSub _ _).subset hs)

theorem transitionCover {xs : List State} (stairs : Staircase xs) (m : Move)
    {x : State} (hx : x ∈ xs) (b : Bool) : Covers (transition m xs) (x.add (m.choice b)) :=
  pruneCover (candidatesSorted stairs m) none (candidatesMem.mpr ⟨x, hx, b, rfl⟩) rfl


/-- Add a common as-yet-unspent key premium to a prefix. -/
def bump (premium : Nat) (s : State) : State := ⟨s.cost, s.key + premium⟩

/-- The executable starts with every cheapest-cost reference in place.
Each flip therefore subtracts its gain directly from the current packed key. -/
def shift (m : Move) (s : State) : State := ⟨s.cost + m.cost, s.key - m.gain⟩

def mergeShift (m : Move) (xs : List State) : List State :=
  prune none (xs.merge (xs.map (shift m)) sortLE)

private theorem pruneBump (n : Nat) (last : Option Nat) (xs : List State) :
    prune (last.map (· + n)) (xs.map (bump n)) = (prune last xs).map (bump n) := by
  induction xs generalizing last with
  | nil => rfl
  | cons x xs ih =>
    have test : improves (last.map (· + n)) (bump n x).key = improves last x.key := by
      cases last <;> simp [improves, bump]
    simp only [List.map_cons, prune, test]
    split
    · rw [List.map_cons]
      exact congrArg (List.cons _) (ih (some x.key))
    · exact ih last

theorem bumpStay (m : Move) (n : Nat) (x : State) :
    bump n (x.add (m.choice false)) = bump (m.gain + n) x := by
  simp [bump, Global.State.add, Move.choice, Nat.add_assoc]

/-- Equal-cost collisions go to the smaller packed key in the merge and
the other candidate fails the strict scan. The common pending premium
preserves both comparisons, and subtraction cannot truncate a valid flip. -/
theorem mergeShiftSpec (m : Move) (n : Nat) (xs : List State) :
    mergeShift m (xs.map (bump (m.gain + n))) = (transition m xs).map (bump n) := by
  have merged (a b : List State) :
      (a.merge b sortLE).map (bump n) = (a.map (bump n)).merge (b.map (bump n)) sortLE :=
    List.map_merge (by intro x _ y _; simp [sortLE, bump])
  have flipped (x : State) : shift m (bump (m.gain + n) x) = bump n (x.add (m.choice true)) := by
    simp [shift, bump, Move.choice, Global.State.add]; omega
  rw [transition, ← pruneBump n none, candidates, merged]
  simp only [mergeShift, Option.map_none, List.map_map, Function.comp_def, bumpStay, flipped]

end LossGate.Priced
