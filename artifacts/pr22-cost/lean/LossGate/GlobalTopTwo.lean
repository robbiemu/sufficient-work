module

public import LossGate.GlobalCenters

/-! Scan the candidate prefixes in (second loss, packed key) order.
    A discarded prefix has two distinct retained witnesses. -/

@[expose] public section

namespace LossGate.Global

structure State where
  cost : Nat
  key : Nat
  deriving DecidableEq, Repr

def Different (xs : List State) : Prop := xs.Pairwise (fun x y => x.key ≠ y.key)
def CostSorted (xs : List State) : Prop := xs.Pairwise (fun x y => x.cost ≤ y.cost)

/-- The witnesses are themselves retained and have distinct, strictly smaller keys. -/
def Covered (xs : List State) (s : State) : Prop :=
  s ∈ xs ∨ ∃ u ∈ xs, ∃ v ∈ xs, u.key < v.key ∧ v.key < s.key ∧
    u.cost ≤ s.cost ∧ v.cost ≤ s.cost

theorem Covered.mono {xs ys : List State} {s : State} (h : Covered xs s)
    (sub : ∀ x ∈ xs, x ∈ ys) : Covered ys s := by
  rcases h with mem | ⟨u, hu, v, hv, rest⟩
  · exact Or.inl (sub _ mem)
  · exact Or.inr ⟨u, sub _ hu, v, sub _ hv, rest⟩

/-- A second pruning can replace either witness by its own two cheaper witnesses. -/
theorem Covered.trans {xs ys : List State} {s : State} (h : Covered xs s)
    (next : ∀ x ∈ xs, Covered ys x) : Covered ys s := by
  rcases h with mem | ⟨u, hu, v, hv, uv, vs, uc, vc⟩
  · exact next _ mem
  · rcases next u hu with keepU | ⟨a, ha, b, hb, ab, bu, ac, bc⟩
    · rcases next v hv with keepV | ⟨a, ha, b, hb, ab, bv, ac, bc⟩
      · exact Or.inr ⟨u, keepU, v, keepV, uv, vs, uc, vc⟩
      · exact Or.inr ⟨a, ha, b, hb, ab, by omega, by omega, by omega⟩
    · exact Or.inr ⟨a, ha, b, hb, ab, by omega, by omega, by omega⟩

inductive Leaders where
  | empty
  | one (best : State)
  | two (best rival : State)

def Leaders.wants : Leaders → State → Bool
  | .two _ v, x => decide (x.key < v.key)
  | _, _ => true

def Leaders.insert (t : Leaders) (x : State) : Leaders :=
  match t with
  | .empty => .one x
  | .one u => if x.key < u.key then .two x u else .two u x
  | .two u v =>
    if x.key < u.key then .two x u
    else if x.key < v.key then .two u x else .two u v

/-- A singleton is the only candidate. With two leaders, every other key
    is at least the runner-up's key. -/
def Leaders.Spec : Leaders → List State → Prop
  | .empty, xs => ∀ x ∈ xs, False
  | .one u, xs => u ∈ xs ∧ ∀ x ∈ xs, x = u
  | .two u v, xs => u ∈ xs ∧ v ∈ xs ∧ u.key < v.key ∧
    ∀ x ∈ xs, x = u ∨ v.key ≤ x.key

theorem Leaders.insertSpec {t : Leaders} {seen : List State} {x : State}
    (good : t.Spec seen) (fresh : ∀ y ∈ seen, x.key ≠ y.key) :
    (t.insert x).Spec (x :: seen) := by
  cases t with
  | empty => simp [Leaders.insert, Leaders.Spec] at good ⊢; grind
  | one u =>
    obtain ⟨hu, only⟩ := good
    have ne := fresh u hu
    by_cases h : x.key < u.key <;>
      simp [Leaders.insert, Leaders.Spec, h] <;> grind
  | two u v =>
    obtain ⟨hu, hv, uv, other⟩ := good
    have ne := fresh u hu
    by_cases first : x.key < u.key
    · simp [Leaders.insert, Leaders.Spec, first]; grind
    · by_cases second : x.key < v.key <;>
        simp [Leaders.insert, Leaders.Spec, first, second] <;> grind

/-- The two leaders over a complete list (the query-time scan). -/
def rank (t : Leaders) : List State → Leaders
  | [] => t
  | x :: xs => rank (t.insert x) xs

private theorem rankAux {xs seen : List State} {t : Leaders}
    (good : t.Spec seen) (unique : Different xs)
    (fresh : ∀ x ∈ xs, ∀ y ∈ seen, x.key ≠ y.key) :
    (rank t xs).Spec (xs.reverse ++ seen) := by
  induction xs generalizing t seen with
  | nil => simpa [rank] using good
  | cons x xs ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp unique
    have f : ∀ z ∈ xs, ∀ y ∈ x :: seen, z.key ≠ y.key := by
      intro z hz y hy
      rcases List.mem_cons.mp hy with rfl | mem
      · exact Ne.symm (head z hz)
      · exact fresh z (by simp [hz]) y mem
    simpa [rank, List.reverse_cons] using ih
      (Leaders.insertSpec good (fresh x (by simp))) tail f

theorem rankSpec (xs : List State) (unique : Different xs) :
    (rank .empty xs).Spec xs := by
  have h := rankAux (xs := xs) (seen := []) (t := .empty) (by simp [Leaders.Spec])
    unique (by simp)
  cases eq : rank .empty xs <;> simpa [eq, Leaders.Spec] using h

theorem Leaders.classify {t : Leaders} {xs : List State} {s : State}
    (good : t.Spec xs) (cover : Covered xs s) :
    match t with
    | .empty => False
    | .one best => s = best
    | .two best rival => s = best ∨ rival.key ≤ s.key := by
  rcases cover with mem | ⟨u, hu, v, hv, uv, vs, _, _⟩
  · cases t <;> simp [Leaders.Spec] at good ⊢ <;> grind
  · cases t <;> simp [Leaders.Spec] at good ⊢ <;> grind

/-- The scan emits exactly the new best or runner-up at each sorted prefix. -/
def scan (t : Leaders) : List State → List State
  | [] => []
  | x :: xs => if t.wants x then x :: scan (t.insert x) xs else scan t xs

theorem scanSublist (t : Leaders) (xs : List State) : (scan t xs).Sublist xs := by
  induction xs generalizing t with
  | nil => exact .slnil
  | cons x xs ih =>
    simp only [scan]
    split
    · exact (ih _).cons_cons _
    · exact (ih _).cons _

private theorem scanAux {t : Leaders} {seen xs : List State}
    (good : t.Spec seen) (sorted : CostSorted xs) (unique : Different xs)
    (earlier : ∀ u ∈ seen, ∀ y ∈ xs, u.cost ≤ y.cost)
    (fresh : ∀ u ∈ seen, ∀ y ∈ xs, u.key ≠ y.key) :
    ∀ s ∈ xs, Covered (scan t xs ++ seen) s := by
  induction xs generalizing seen t with
  | nil => simp
  | cons x xs ih =>
    obtain ⟨lo, tailSort⟩ := List.pairwise_cons.mp sorted
    obtain ⟨ne, tailUnique⟩ := List.pairwise_cons.mp unique
    intro s hs
    by_cases take : t.wants x
    · rw [scan, ite_eq_left take]
      rcases List.mem_cons.mp hs with rfl | mem
      · exact Or.inl (by simp)
      · have ext := Leaders.insertSpec (x := x) good (fun u hu =>
          Ne.symm (fresh u hu x (by simp)))
        have h := ih ext tailSort tailUnique
          (fun u hu v hv => by
            rcases List.mem_cons.mp hu with rfl | old
            · exact lo v hv
            · exact earlier u old v (by simp [hv]))
          (fun u hu v hv => by
            rcases List.mem_cons.mp hu with rfl | old
            · exact ne v hv
            · exact fresh u old v (by simp [hv]))
          s mem
        exact h.mono (by simp; grind)
    · rw [scan, ite_eq_right take]
      rcases List.mem_cons.mp hs with rfl | mem
      · cases t with
        | empty => simp [Leaders.wants] at take
        | one u => simp [Leaders.wants] at take
        | two u v =>
          obtain ⟨hu, hv, uv, _⟩ := good
          have notEq := fresh v hv s (by simp)
          simp [Leaders.wants] at take
          exact Or.inr ⟨u, by simp [hu], v, by simp [hv], uv, by omega,
            earlier u hu s (by simp), earlier v hv s (by simp)⟩
      · exact ih good tailSort tailUnique
          (fun u hu y hy => earlier u hu y (by simp [hy]))
          (fun u hu y hy => fresh u hu y (by simp [hy])) s mem

def sortLE (x y : State) : Bool :=
  decide (x.cost < y.cost ∨ (x.cost = y.cost ∧ x.key ≤ y.key))

def compress (xs : List State) : List State := scan .empty (xs.mergeSort sortLE)

private theorem sortedPairs (xs : List State) : CostSorted (xs.mergeSort sortLE) := by
  have h := List.pairwise_mergeSort (le := sortLE)
    (by intro a b c; simp [sortLE]; omega) (by intro a b; simp [sortLE]; omega) xs
  exact h.imp (by intro x y hxy; simp [sortLE] at hxy; omega)

theorem compressSorted (xs : List State) : CostSorted (compress xs) :=
  (sortedPairs xs).sublist (scanSublist _ _)

theorem compressSub {xs : List State} {s : State} (h : s ∈ compress xs) : s ∈ xs :=
  (List.mergeSort_perm _ _).mem_iff.mp ((scanSublist _ _).subset h)

private theorem sortedDifferent {xs : List State} (unique : Different xs) :
    Different (xs.mergeSort sortLE) :=
  (List.mergeSort_perm _ _).symm.pairwise unique (fun h => Ne.symm h)

theorem compressDifferent {xs : List State} (unique : Different xs) : Different (compress xs) :=
  (sortedDifferent unique).sublist (scanSublist _ _)

theorem compressCovers {xs : List State} (unique : Different xs) {s : State} (hs : s ∈ xs) :
    Covered (compress xs) s := by
  have h := scanAux (t := .empty) (seen := []) (xs := xs.mergeSort sortLE)
    (by simp [Leaders.Spec]) (sortedPairs xs) (sortedDifferent unique) (by simp) (by simp)
    s ((List.mergeSort_perm _ _).mem_iff.mpr hs)
  simpa [compress] using h

end LossGate.Global
