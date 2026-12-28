module

public import DecisionCertificates.Prefix.Coefficients

/-! A short exact restart can process the columns before the cut in either
order. Keep them through fraction-free elimination and contract afterwards,
or contract them against the fixed prefix errors before any pivot.
The matrix supplied here contains the suffix triangle and the cross block.
The theorem compares the two exact rational computations. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Contracted

open Coefficients

variable {p w : Nat} {β : Type}

structure Table (w : Nat) (β : Type) where
  den : Rat
  gram : Fin w → Vec w
  cross : Fin w → β

def combine (a b d x y : Rat) : Rat := (a*x - b*y) / d

def columns (a b d : Rat) (x y : Vec p) : Vec p :=
  fun k => combine a b d (x k) (y k)

/-- At pivot j only rows i < j change. Only their lower triangle matters. -/
def pivot (update : Rat → Rat → Rat → β → β → β)
    (t : Table w β) (j : Fin w) : Table w β :=
  let a := t.gram j j
  ⟨a,
    fun i k => if i < j ∧ k ≤ i then
      combine a (t.gram j i) t.den (t.gram i k) (t.gram j k)
      else t.gram i k,
    fun i => if i < j then
      update a (t.gram j i) t.den (t.cross i) (t.cross j)
      else t.cross i⟩

def contract (f : Vec p) (t : Table w (Vec p)) : Table w Rat :=
  ⟨t.den, t.gram, fun i => dot f (t.cross i)⟩

/-- A score for row j after freezing suffix residuals B*q[k] - 3*b[k]
for k < j. The supplied weights b here are the integer lift in grid order. -/
def score (t : Table w Rat) (B : Rat) (b e : Vec w) (j : Fin w) : Rat :=
  let z := t.gram j j
  (3*b j*z - t.cross j - dot (t.gram j) (fun k => if k < j then e k else 0)) / (B*z)

def read (t : Table w Rat) (B : Rat) (b : Vec w) :
    List (Fin w) → Vec w → List (Rat × Int)
  | [], _ => []
  | j :: rows, e =>
    let s := score t B b e j
    let q := code s
    (s, q) :: read t B b rows (fun k => if k = j then B*(q : Rat)-3*b j else e k)

/-- Choose reverse order for pivots and forward order for reads. The
commutation actually works for any common schedule. Nonzero pivots,
exact integer division, and identification with a damped solve concern
the direct solver and are separate from this equality. -/
def Challenge : Prop :=
  ∀ {p w : Nat} (f : Vec p) (t : Table w (Vec p)) (steps order : List (Fin w))
      (B : Rat) (b : Vec w),
    read (contract f (steps.foldl (pivot columns) t)) B b order (fun _ => 0) =
    read (steps.foldl (pivot combine) (contract f t)) B b order (fun _ => 0)

end DecisionCertificates.Prefix.Contracted
