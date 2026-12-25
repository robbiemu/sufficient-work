module

public import CutOrder.Key

@[expose] public section

open Std Lean.Grind

namespace CutOrder

variable {R : Type} {n : Nat} [Field R] [LT R] [DecidableLT R]

def precedes (rows : Fin n → Row R) (i j : Fin n) : Bool :=
  (rows i).key.before (rows j).key

/-- Keys are used only while sorting. Materialize both vectors before querying. -/
def prepare (rows : Fin n → Row R) : Cache n :=
  let ids := (List.finRange n).mergeSort (precedes rows)
  ⟨⟨ids.toArray, by simp [ids]⟩, Vector.ofFn fun i => decide ((rows i).b < 0)⟩

theorem prepare_order (rows : Fin n → Row R) :
    (prepare rows).order.toList = (List.finRange n).mergeSort (precedes rows) := by
  simp [prepare]

theorem prepare_permutation (rows : Fin n → Row R) : (prepare rows).Permutation := by
  rw [Cache.Permutation, prepare_order]
  exact List.mergeSort_perm _ _

theorem prepare_negative (rows : Fin n → Row R) (i : Fin n) :
    (prepare rows).negative[i.val] = true ↔ (rows i).b < 0 := by
  simp [prepare]

variable [LE R] [LawfulOrderLT R] [IsLinearOrder R]

theorem prepare_sorted (rows : Fin n → Row R) (i j : Fin n) (lt : i < j) :
    precedes rows ((prepare rows).idAt i) ((prepare rows).idAt j) = true := by
  have pairs : (prepare rows).order.toList.Pairwise (fun a b => precedes rows a b = true) := by
    rw [prepare_order]
    apply List.pairwise_mergeSort (le := precedes rows)
    · intro a b c
      exact Key.trans (rows a).key (rows b).key (rows c).key
    · intro a b
      exact Key.total (rows a).key (rows b).key
  have h := List.pairwise_iff_getElem.mp pairs i.val j.val (by simp) (by simp) lt
  simpa [Cache.idAt] using h

variable [OrderedRing R]

theorem prepare_test {rows : Fin n → Row R} {t : R} {q : Fin n → Bool}
    (exactBits : Exact rows t q) (j : Fin n) :
    (prepare rows).test q j = (rows ((prepare rows).idAt j)).key.passed t := by
  let i := (prepare rows).idAt j
  have h : (prepare rows).negative[i.val] = decide ((rows i).b < 0) := by
    simp [prepare]
  change orient (prepare rows).negative[i.val] (q i) = (rows i).key.passed t
  rw [h]
  exact (rows i).test_key t (q i) (exactBits i)

theorem prepare_monotone {rows : Fin n → Row R} {t : R} {q : Fin n → Bool}
    (exactBits : Exact rows t q) : (prepare rows).Monotone q := by
  intro i j lt
  rw [prepare_test exactBits i, prepare_test exactBits j]
  exact Key.earlier _ _ t (prepare_sorted rows i j lt)

end CutOrder
