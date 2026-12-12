module

public import KVReads.Halfspace.Geometry.Base

/-!
# Halfspace query receipts

A visit opens a tree node. A child inspection buys the label, cached count and
signed sums, and pointer at its parent. A pure child costs an inspection but no
visit. These counters include repeated accesses, before any staging discount.
-/

@[expose] public section

namespace KVReads.Halfspace

/-- Expose indexed reads from an already materialized array. The writer and
reader pass `Vector.ofFn` results here, never a deferred subtree computation. -/
@[noinline] def lookup {k : ℕ} {α : Type} (xs : Vector α k) (i : Fin k) : α := xs[i]

@[simp] theorem lookup_ofFn {k : ℕ} {α : Type} (f : Fin k → α) (i : Fin k) :
    lookup (Vector.ofFn f) i = f i := by simp [lookup]

@[simp] theorem lookup_ofFn_eq {k : ℕ} {α : Type} (f : Fin k → α) :
    lookup (Vector.ofFn f) = f := funext (lookup_ofFn f)

/-- The actual return value of a paid halfspace traversal. -/
structure Reply (d : ℕ) where
  count : ℕ
  sum : Fin d → ℤ
  visits : ℕ
  inspections : ℕ

namespace Reply

variable {d : ℕ}

/-- An excluded child has no contribution and no recursive cost. -/
def empty : Reply d := ⟨0, fun _ => 0, 0, 0⟩

/-- Sum already materialized child replies and charge the current node.
The child array ensures each recursive call takes place once. -/
def collect {k : ℕ} (results : Vector (Reply d) k) : Reply d :=
  ⟨∑ i, (lookup results i).count,
    lookup (Vector.ofFn fun j => ∑ i, (lookup results i).sum j),
    1 + ∑ i, (lookup results i).visits,
    k + ∑ i, (lookup results i).inspections⟩

end Reply

end KVReads.Halfspace
