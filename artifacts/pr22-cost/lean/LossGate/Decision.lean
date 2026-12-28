module

public import LossGate.Reduction

/-! An optimistic solve and the release conditions for the two contracts. -/

@[expose] public section

namespace LossGate

inductive Reply where
  | abstain
  | infeasible
  | winner (mask : Nat) (price : Option Nat)
  deriving Repr, DecidableEq

/-- The comparison ranges over *all* original masks. Abstention makes no claim. -/
def Correct (priced : Bool) (t : Truth) (n B : Nat) : Reply → Prop
  | .abstain => True
  | .infeasible => ∀ m < 2^n, B < (total t n m).cost
  | .winner m price =>
    m < 2^n ∧ (total t n m).cost ≤ B ∧
    price = (if priced then some (total t n m).price else none) ∧
    ∀ k < 2^n, (total t n k).cost ≤ B →
      AtMost (total t n m).price m (total t n k).price k

def possible (r : Rows) (n B : Nat) : List Point :=
  (points r n).filter (fun x => decide (x.lo.cost ≤ B))

def lowerKey (n : Nat) (x : Point) : Nat := (x.lo.price <<< n) + x.mask

/-- Interface to a lower-cost solve, independent of the search algorithm. -/
def Minimum (xs : List Point) : Option Point → Prop
  | none => ∀ y ∈ xs, False
  | some x => x ∈ xs ∧ ∀ y ∈ xs, AtMost x.lo.price x.mask y.lo.price y.mask

def separate (x : Point) (xs : List Point) : Bool :=
  xs.all (fun y => decide (x.mask = y.mask ∨ Earlier x.hi.price x.mask y.lo.price y.mask))

def assess (priced : Bool) (B : Nat) (xs : List Point) : Option Point → Reply
  | none => .infeasible
  | some x =>
    if x.hi.cost ≤ B ∧ (priced || separate x xs) then
      .winner x.mask (if priced then some x.lo.price else none)
    else .abstain

variable {priced : Bool} {r : Rows} {t : Truth} {n B : Nat}

private theorem possibleValid (valid : Valid priced r t n) {x : Point}
    (hx : x ∈ possible r n B) :
    x.mask < 2^n ∧ Contains priced x.toBounds (total t n x.mask) :=
  retainedValid valid x (List.mem_filter.mp hx).1

/-- No truly feasible original mask can escape this comparison. -/
theorem possibleCover (valid : Valid priced r t n) {m : Nat} (hm : m < 2^n)
    (ok : (total t n m).cost ≤ B) :
    ∃ y ∈ possible r n B, AtMost (total t n y.mask).price y.mask (total t n m).price m := by
  obtain ⟨y, hy, key, cost⟩ := retainedCover valid m hm
  have lower := (retainedValid valid y hy).2.2.2.1
  exact ⟨y, List.mem_filter.mpr ⟨hy, decide_eq_true (by omega)⟩, key⟩

theorem lowerSolve (valid : Valid priced r t n) (B : Nat) :
    Minimum (possible r n B) ((possible r n B).minOn? (lowerKey n)) := by
  cases choice : (possible r n B).minOn? (lowerKey n) with
  | none =>
    intro y hy
    have := List.isSome_minOn?_of_mem (f := lowerKey n) hy
    simp [choice] at this
  | some x =>
    have hx := List.minOn?_mem choice
    refine ⟨hx, ?_⟩
    intro y hy
    apply (packedKey (possibleValid valid hx).1 (possibleValid valid hy).1).mp
    have := List.apply_get_minOn?_le_of_mem (f := lowerKey n) hy
    simpa [choice, lowerKey] using this

/-- Exact first prices use only optimistic optimality. For intervals we
    compare against every other possible mask, even a dominated lower key. -/
private theorem comparePossible {x y : Point} {xs : List Point} {v w : Loss}
    (hx : Contains priced x.toBounds v) (hy : Contains priced y.toBounds w)
    (same : x.mask = y.mask → v = w) (mem : y ∈ xs)
    (lower : AtMost x.lo.price x.mask y.lo.price y.mask)
    (check : (priced || separate x xs) = true) :
    AtMost v.price x.mask w.price y.mask := by
  simp only [Contains] at hx hy
  rcases Bool.or_eq_true_iff.mp check with h | h
  · have := hx.2.2.2.2 h
    unfold AtMost at *
    omega
  · have sep := of_decide_eq_true (List.all_eq_true.mp h y mem)
    rcases sep with eq | strict
    · simp [AtMost, eq, same eq]
    · unfold Earlier at strict
      unfold AtMost
      omega

theorem assessCorrect (valid : Valid priced r t n) {choice : Option Point}
    (solved : Minimum (possible r n B) choice) :
    Correct priced t n B (assess priced B (possible r n B) choice) := by
  cases choice with
  | none =>
    intro m hm
    apply Nat.lt_of_not_ge
    intro ok
    obtain ⟨y, hy, _⟩ := possibleCover valid hm ok
    exact solved y hy
  | some x =>
    obtain ⟨hx, best⟩ := solved
    obtain ⟨size, bound⟩ := possibleValid valid hx
    simp only [assess]
    split
    · rename_i pass
      refine ⟨size, Nat.le_trans bound.2.2.2.1 pass.1, ?_, ?_⟩
      · cases priced <;> simp [Contains] at bound ⊢
        omega
      intro k hk ok
      obtain ⟨y, hy, key⟩ := possibleCover valid hk ok
      have wins := comparePossible bound (possibleValid valid hy).2
        (congrArg (total t n)) hy (best y hy) pass.2
      unfold AtMost at *
      omega
    · trivial

end LossGate
