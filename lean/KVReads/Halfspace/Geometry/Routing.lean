module

public import KVReads.Halfspace.Geometry.Writer
public import KVReads.Halfspace.Geometry.Simplex
public import KVReads.Halfspace.Geometry.Budget

/-!
# Routing at a published node

Compile the sample planes to exact intersections. A live query chooses
one common simplex and then reads each child's signature. Every pure
decision is correct, and the full set of mixed children obeys the local
budget. All three conclusions refer to the same executable `choose`.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {R C : Type} {d : ℕ}

structure Checked (K : R → Key d) (rows : Finset R) (groups : C → Finset R)
    (h : Header d) (labels : C → Label d) : Prop
    extends CheckedGroups K rows groups h labels where
  built : h = publish h.sample

def choose (h : Header d) (Q : Key d) (T : ℤ) : Label d → Decision :=
  classify (support h (query Q T))

theorem publish_support (s : List (Key d)) (Q : Key d) (T : ℤ) :
    Supports (publish s) (query Q T) (support (publish s) (query Q T)) :=
  support_spec (cell_hull s (query_cube Q T))

namespace Checked

variable {K : R → Key d} {rows : Finset R} {groups : C → Finset R}
    {h : Header d} {labels : C → Label d} (ok : Checked K rows groups h labels)

include ok

theorem supports (Q : Key d) (T : ℤ) :
    Supports h (query Q T) (support h (query Q T)) := by
  rw [ok.built]
  exact publish_support _ _ _

theorem accept (Q : Key d) (T : ℤ) (c : C) (hc : choose h Q T (labels c) = .accept) :
    ∀ i ∈ groups c, T ≤ dot Q (K i) := by
  intro i hi
  rw [ok.uniform c i hi] at hc
  exact (ok.supports Q T).accept hc

theorem reject (Q : Key d) (T : ℤ) (c : C) (hc : choose h Q T (labels c) = .reject) :
    ∀ i ∈ groups c, dot Q (K i) < T := by
  intro i hi
  rw [ok.uniform c i hi] at hc
  exact (ok.supports Q T).reject hc

theorem mixed [DecidableEq R] [Fintype C] (Q : Key d) (T : ℤ) :
    2 * (∑ c with choose h Q T (labels c) = .recurse, (groups c).card) ≤ rows.card :=
  (ok.supports Q T).mixed ok.toCheckedGroups

end Checked

end KVReads.Halfspace.Geometry
