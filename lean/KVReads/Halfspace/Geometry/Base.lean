module

public import Mathlib.Data.Fintype.Fin
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.Ring.Int.Defs

/-!
# Integer halfspace interface

After scaling to integer units, both the range index and its caller use the
same inclusive predicate `T ≤ dot Q k`. At a branching node the paid metadata
chooses one of three actions for each child.
-/

@[expose] public section

namespace KVReads.Halfspace

def dot {d : ℕ} (Q k : Fin d → ℤ) : ℤ := ∑ j, Q j * k j

inductive Decision where
  | accept
  | reject
  | recurse
  deriving DecidableEq, Repr

end KVReads.Halfspace
