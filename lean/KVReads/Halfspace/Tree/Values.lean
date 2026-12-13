module

public import KVReads.Halfspace.Tree.Basic

/-!
# One source-vector read per aggregate member

The fold materializes each value vector when encountered. Associativity
and commutativity of coordinatewise integer addition make its order
irrelevant. The specification recovers the finite sum at every coordinate.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {d n : ℕ}

def packedAdd (a b : Vector ℤ d) : Vector ℤ d :=
  Vector.ofFn fun j => lookup a j + lookup b j

instance : Std.Associative (@packedAdd d) where
  assoc a b c := by
    apply Vector.ext
    intro i hi
    simp only [packedAdd, Vector.getElem_ofFn, lookup_ofFn_eq, add_assoc]

instance : Std.Commutative (@packedAdd d) where
  comm a b := by
    apply Vector.ext
    intro i hi
    simp only [packedAdd, Vector.getElem_ofFn, add_comm]

def packedSum (V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) : Vector ℤ d :=
  rows.fold packedAdd (Vector.ofFn fun _ => 0) fun i => Vector.ofFn (V i)

@[simp] theorem packedSum_eq (V : Fin n → Fin d → ℤ) (rows : Finset (Fin n)) (j : Fin d) :
    lookup (packedSum V rows) j = ∑ i ∈ rows, V i j := by
  unfold packedSum
  induction rows using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [Finset.fold_insert hi, Finset.sum_insert hi]
    simp only [packedAdd, lookup_ofFn_eq, ih]

end KVReads.Halfspace
