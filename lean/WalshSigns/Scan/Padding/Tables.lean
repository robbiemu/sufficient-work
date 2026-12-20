module

public import WalshSigns.Scan.Padding.Index
public import Mathlib.Data.List.FinRange
import Mathlib.Tactic.Ring

/-! Inverse addresses by enumeration and scatter. Only the forward maps occur in
the array writers, so no integer quotient or remainder is needed for lookup. -/

@[expose] public section

namespace WalshSigns.Scan.Padding

open CappedEnergy (Slots)
open Outer (Label)

variable {α β : Type} {m n : ℕ}

def pairs (f : Bool → α → β) (xs : List α) : List β :=
  xs.flatMap fun x => [f true x, f false x]

private theorem pairs_mem (f : Bool → α → β) (b : Bool) (x : α) {xs : List α} (hx : x ∈ xs) :
    f b x ∈ pairs f xs := by
  apply List.mem_flatMap.mpr
  exact ⟨x, hx, by cases b <;> simp⟩

private theorem pairs_length (f : Bool → α → β) (xs : List α) :
    (pairs f xs).length = 2 * xs.length := by
  unfold pairs
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [List.flatMap_cons, List.length_append, ih]
    change 2 + 2 * xs.length = 2 * (xs.length + 1)
    ring

def slots : (n : ℕ) → List (Slots n)
  | 0 => [()]
  | n + 1 => pairs (fun b j => (b, j)) (slots n)

def labels (m : ℕ) : List (Label m) :=
  pairs (fun b j => (j, b)) (List.finRange m)

theorem slots_mem (n : ℕ) (k : Slots n) : k ∈ slots n := by
  induction n with
  | zero =>
    have h (x : Unit) : x ∈ [()] := by simp
    exact h k
  | succ n ih =>
    obtain ⟨b, j⟩ := k
    exact pairs_mem (fun b j => (b, j)) b j (ih j)

theorem labels_mem (l : Label m) : l ∈ labels m :=
  pairs_mem (fun b j => (j, b)) l.2 l.1 (List.mem_finRange _)

theorem slots_length (n : ℕ) : (slots n).length = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change (pairs (fun b j => (b, j)) (slots n)).length = _
    rw [pairs_length, ih, pow_succ, Nat.mul_comm]

theorem labels_length (m : ℕ) : (labels m).length = 2 * m := by
  rw [labels, pairs_length, List.length_finRange]

/-- Only forward addresses are evaluated during writes. -/
def scatter (f : α → Fin n) : List α → Vector (Option α) n → Vector (Option α) n
  | [], v => v
  | x :: xs, v => scatter f xs (v.set (f x).val (some x))

private theorem scatter_read (e : α ≃ Fin n) (xs : List α) (v : Vector (Option α) n) (x : α)
    (hx : x ∈ xs ∨ v[(e x).val] = some x) :
    (scatter e xs v)[(e x).val] = some x := by
  induction xs generalizing v with
  | nil => exact hx.resolve_left List.not_mem_nil
  | cons y ys ih =>
    rw [scatter]
    apply ih
    by_cases he : x = y
    · subst y
      exact Or.inr (Vector.getElem_set_self _)
    · have hne : (e y).val ≠ (e x).val := fun h => he (e.injective (Fin.ext h)).symm
      rw [Vector.getElem_set_ne _ _ hne]
      simpa [he] using hx

def slotTable (n : ℕ) : Vector (Option (Slots n)) (2 ^ n) :=
  scatter (slotsEquiv n) (slots n) (Vector.replicate _ none)

def labelTable (m : ℕ) : Vector (Option (Label m)) (2 * m) :=
  scatter (labelEquiv m) (labels m) (Vector.replicate _ none)

theorem slotTable_read (k : Fin (2 ^ n)) :
    (slotTable n)[k.val] = some ((slotsEquiv n).symm k) := by
  have h := scatter_read (slotsEquiv n) (slots n) (Vector.replicate _ none)
    ((slotsEquiv n).symm k) (Or.inl (slots_mem _ _))
  simpa only [slotTable, Equiv.apply_symm_apply] using h

/-- Store both the side and the numeric address of each parent at setup.
The walk can then drop a bit with one lookup even at large depths. -/
def parentTable (n : ℕ) : Vector (Option (Bool × Fin (2^n))) (2^(n+1)) :=
  let children := slotTable (n+1)
  Vector.ofFn fun k => children[k.val].map fun j => (j.1, slotsEquiv n j.2)

theorem parentTable_read (b : Bool) (j : Slots n) :
    (parentTable n)[(slotsEquiv (n+1) (b,j)).val] = some (b, slotsEquiv n j) := by
  simp only [parentTable, Vector.getElem_ofFn, slotTable_read]
  have h := (slotsEquiv (n+1)).symm_apply_apply (b,j)
  exact congrArg (fun x : Slots (n+1) => some (x.1, slotsEquiv n x.2)) h

theorem labelTable_read (k : Fin (2 * m)) :
    (labelTable m)[k.val] = some ((labelEquiv m).symm k) := by
  have h := scatter_read (labelEquiv m) (labels m) (Vector.replicate _ none)
    ((labelEquiv m).symm k) (Or.inl (labels_mem _))
  simpa only [labelTable, Equiv.apply_symm_apply] using h

theorem table_index {d : ℕ} (j : Fin d) :
    (slotTable (height d))[(Fin.castLE (width_ge d) j).val] = some (index d j) :=
  slotTable_read (Fin.castLE (width_ge d) j)

end WalshSigns.Scan.Padding
