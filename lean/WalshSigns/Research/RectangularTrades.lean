module

/-!
A counterexample to generation by rectangular trades at one fixed real
Hadamard matrix. The order is four. The kernel checks the finite part,
and induction on lists covers combinations of arbitrary length.
-/

namespace WalshSigns.RectangularTrades

public section

abbrev Index := Fin 4
abbrev Line := Index → Bool
abbrev Table := Index → Line

/-- Bits represent signs, with true for minus. -/
def sign (b : Bool) : Int := if b then -1 else 1

def dot (x y : Line) : Int :=
  sign (x 0) * sign (y 0) + sign (x 1) * sign (y 1) +
  sign (x 2) * sign (y 2) + sign (x 3) * sign (y 3)

def Hadamard (a : Table) : Prop := ∀ i j, i ≠ j → dot (a i) (a j) = 0

instance (a : Table) : Decidable (Hadamard a) :=
  inferInstanceAs (Decidable (∀ i j : Index, i ≠ j → dot (a i) (a j) = 0))

def add (a b : Table) : Table := fun i j => a i j ^^ b i j

def rectangle (r c : Line) : Table := fun i j => r i && c j

def Trade (a x : Table) : Prop := Hadamard (add a x)

def Rectangular (a x : Table) : Prop :=
  Trade a x ∧ ∃ r c, x = rectangle r c

def combine : List Table → Table
  | [] => fun _ _ => false
  | x :: xs => add x (combine xs)

def line (a b c d : Bool) : Line
  | 0 => a
  | 1 => b
  | 2 => c
  | _ => d

def base : Table
  | 0 => line false false false false
  | 1 => line false true false true
  | 2 => line false false true true
  | _ => line false true true false

def moved : Table
  | 0 => base 0
  | 1 => base 2
  | 2 => base 3
  | _ => base 1

def change : Table := add base moved

/-- The two off-diagonal entries of the form from the paper differ by
this six-cell parity for the chosen basis vectors. -/
def parity (x : Table) : Bool :=
  x 0 1 ^^ x 0 2 ^^ x 1 2 ^^ x 1 3 ^^ x 2 1 ^^ x 2 3

private theorem pair : ∀ a b c d : Bool, ((a ^^ b) ^^ (c ^^ d)) = ((a ^^ c) ^^ (b ^^ d)) := by
  decide

theorem parity_add (x y : Table) :
    parity (add x y) = (parity x ^^ parity y) := by
  unfold parity add
  rw [pair (x 0 1) (y 0 1) (x 0 2) (y 0 2),
      pair _ _ (x 1 2) (y 1 2), pair _ _ (x 1 3) (y 1 3),
      pair _ _ (x 2 1) (y 2 1), pair _ _ (x 2 3) (y 2 3)]

private theorem line_eta (r : Line) : line (r 0) (r 1) (r 2) (r 3) = r := by
  funext i
  match i with
  | 0 | 1 | 2 | 3 => rfl

set_option maxRecDepth 4096 in
set_option maxHeartbeats 3000000 in
private theorem all_rectangles : ∀ a b c d e f g h : Bool,
    let x := rectangle (line a b c d) (line e f g h)
    Hadamard (add base x) → parity x = false := by
  decide

theorem rectangle_parity {x : Table} (hx : Rectangular base x) :
    parity x = false := by
  obtain ⟨ht, r, c, rfl⟩ := hx
  have h := all_rectangles (r 0) (r 1) (r 2) (r 3) (c 0) (c 1) (c 2) (c 3)
  rw [line_eta, line_eta] at h
  exact h ht

theorem combination_parity (xs : List Table) (hs : ∀ x ∈ xs, Rectangular base x) :
    parity (combine xs) = false := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [combine, parity_add, rectangle_parity (hs x (by simp)),
      ih (fun y hy => hs y (by simp [hy]))]
    rfl

/-- All summands must be legal trades on the same starting matrix.
There is no restriction on their number or order. -/
theorem counterexample :
    Hadamard base ∧ Trade base change ∧
    ∀ xs : List Table, (∀ x ∈ xs, Rectangular base x) → combine xs ≠ change := by
  refine ⟨by decide, show Hadamard (add base change) by decide, ?_⟩
  intro xs hs heq
  have h := combination_parity xs hs
  rw [heq] at h
  exact (by decide : parity change ≠ false) h

end

end WalshSigns.RectangularTrades

#print axioms WalshSigns.RectangularTrades.counterexample
