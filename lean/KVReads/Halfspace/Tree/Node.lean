module

public import KVReads.Halfspace.Tree.Basic

/-!
# Stored pages and the executable reader

A page records a constant-key leaf or a directory of child labels,
aggregates and pointers. The header search runs at the current node.
Only a mixed label follows a pointer. A descent passes the original query
and threshold. Row sets occur only on the writer side.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {d : ℕ} {H L : Type}

/-- A concrete page search result. Returning this record forces the
query-cell search before the child loop. The size refers to the chosen
support and the decision code closes over that same support. -/
structure Dispatch (L : Type) where
  supportSize : ℕ
  act : L → Decision

abbrev Choose (d : ℕ) (H L : Type) := H → (Fin d → ℤ) → ℤ → Dispatch L

/-- Summary stored in a leaf or in a child entry at its parent. -/
structure Aggregate (d : ℕ) where
  count : ℕ
  sum : Vector ℤ d

def Aggregate.take (a : Aggregate d) : Reply d := ⟨a.count, lookup a.sum, 0, 0⟩

/-- The last field indexes the child pages. The writer constructs it by
partial application of `lookup` to an array of already written pages. -/
inductive Tree (d : ℕ) (H L : Type) where
  | leaf (key : Vector ℤ d) (answer : Aggregate d)
  | branch (header : H) {k : ℕ} (tag : Vector L k)
      (answer : Vector (Aggregate d) k) (child : Fin k → Tree d H L)

namespace Tree

/-- Charge exactly one visit and no child inspections for a leaf. -/
def readLeaf (Q : Fin d → ℤ) (T : ℤ) (key : Vector ℤ d) (a : Aggregate d) :
    Reply d :=
  let result := if T ≤ dot Q (lookup key) then a.take else Reply.empty
  { result with visits := 1 }

/-- Select a cached aggregate, omit it, or pay for the child traversal.
The thunk keeps the recursive call out of both pure branches. -/
def inspect (decision : Decision) (a : Aggregate d) (descend : Unit → Reply d) :
    Reply d :=
  match decision with
  | .accept => a.take
  | .reject => .empty
  | .recurse => descend ()

/-- Inclusive integer halfspace query. There is no access to the original
key or value arrays, or to a child page on either pure branch. -/
def read (choose : Choose d H L) (Q : Fin d → ℤ) (T : ℤ) : Tree d H L → Reply d
  | .leaf key a => readLeaf Q T key a
  | .branch h tags a child =>
    let route := choose h Q T
    Reply.collect (Vector.ofFn fun c =>
      inspect (route.act (lookup tags c)) (lookup a c) fun _ =>
        read choose Q T (child c))

end Tree

end KVReads.Halfspace
