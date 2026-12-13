module

public import KVReads.Halfspace.Sampling.Round

/-!
# Sequential access to finite random tapes

A scalar cursor indexes the original tape directly. No chain of successor
closures accumulates across failed rounds. The inner loop stores accepted
row IDs in an array and returns immediately at the first missing slot.
Both loops implement the same stopping rules used in the counting proof.
-/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {α β : Type} {k m s : ℕ}

def firstFrom (f : α → Option β) (t : Fin k → α) :
    (a l : ℕ) → a+l ≤ k → Option β
  | _, 0, _ => none
  | a, l+1, h =>
    match f (t ⟨a, by omega⟩) with
    | some y => some y
    | none => firstFrom f t (a+1) l (by omega)

private theorem firstFrom_eq (f : α → Option β) (t : Fin k → α)
    (a l : ℕ) (h : a+l ≤ k) :
    firstFrom f t a l h = firstResult f (fun i : Fin l => t ⟨a+i.val, by omega⟩) := by
  induction l generalizing a with
  | zero => rfl
  | succ l ih =>
    rw [firstFrom, firstResult]
    simp only [Fin.val_zero, Nat.add_zero, Fin.val_succ, ← Nat.add_assoc, Nat.add_right_comm a _ 1, ih]
    cases f (t ⟨a, by omega⟩) <;> rfl

def indexed (f : α → Option β) (t : Fin k → α) := firstFrom f t 0 k (by omega)

theorem indexed_eq (f : α → Option β) (t : Fin k → α) : indexed f t = firstResult f t := by
  simp only [indexed, firstFrom_eq, Nat.zero_add, Fin.eta]

def fillFrom (t : Fin k → Option α) :
    (a l : ℕ) → a+l ≤ k → Array α → Option (Array α)
  | _, 0, _, out => some out
  | a, l+1, h, out =>
    match t ⟨a, by omega⟩ with
    | none => none
    | some x => fillFrom t (a+1) l (by omega) (out.push x)

private theorem cons_append (out : Array α) (x : α) (xs : Fin k → α) :
    out.push x ++ Array.ofFn xs = out ++ Array.ofFn (Fin.cons x xs) := by
  apply Array.toList_inj.mp
  simp [List.ofFn_succ]

private theorem fillFrom_eq (t : Fin k → Option α) (a l : ℕ) (h : a+l ≤ k) (out : Array α) :
    fillFrom t a l h out =
      (collectRows (fun i : Fin l => t ⟨a+i.val, by omega⟩)).map (fun x => out ++ Array.ofFn x) := by
  induction l generalizing a out with
  | zero => simp [fillFrom, collectRows, Array.ofFn_zero]
  | succ l ih =>
    rw [fillFrom, collectRows]
    simp only [Fin.val_zero, Nat.add_zero, Fin.val_succ, ← Nat.add_assoc, Nat.add_right_comm a _ 1, ih]
    split
    · simp_all
    · rename_i x hx
      rw [hx]
      cases collectRows (fun i : Fin l => t ⟨a+1+i.val, by omega⟩) <;> simp [cons_append]

def drawArray (t : RoundTape m s) : Option (Draw m s) := do
  let xs ← fillFrom (fun j => indexed (cell m) (t j)) 0 s (by omega) #[]
  if h : xs.size = s then
    let v : Vector (Fin m) s := ⟨xs, h⟩
    some (fun j => v[j])
  else none

theorem drawArray_eq (t : RoundTape m s) : drawArray t = candidate t := by
  simp only [drawArray, fillFrom_eq, Nat.zero_add, Fin.eta, indexed_eq, candidate, row]
  cases collectRows (fun j => firstResult (cell m) (t j)) with
  | none => rfl
  | some x => simp

def trials (check : Draw m s → Bool) (t : Tape m s) : Option (Draw m s) :=
  indexed (fun u => (drawArray u).filter check) t

theorem trials_eq (check : Draw m s → Bool) (t : Tape m s) :
    trials check t = firstResult (attempt check) t := by
  simp only [trials, indexed_eq, drawArray_eq]
  rfl

end KVReads.Halfspace.Sampling
