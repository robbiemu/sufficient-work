module

public import DecisionCertificates.StrictCutoff.TemplateChallenge

/-! From one nonnegative sum of squares to bounds on every label
and both sides of the remaining tail. The optional logit perturbations
also cover an indistinguishable input of the linear reader. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve

open Std Lean.Grind OrderedRing Field.IsOrdered Signs Mass

attribute [local instance] Semiring.natCast

variable {ι α : Type} [Field α]

structure Row (α : Type) where
  w0 : α
  w1 : α
  w2 : α

def eval (w : Row α) (s z : α) : α := w.w0 + s*w.w1 + (s^2+z)*w.w2

def base (bit : Bool) : α := if bit then 1 else 4

def a (w : Row α) (i : α) (bit : Bool) : α := eval w i 0 - base bit

def b (w : Row α) (i : α) (bit : Bool) : α :=
  w.w1 + 2*i*w.w2 - (base bit - 4)/i

def error (w : Row α) (i : α) (bit : Bool) : α :=
  (a w i bit)^2 + (b w i bit)^2 + (w.w2+8)^2

def budget (l : List ι) (W : ι → Row α) (pos : ι → α) (bits : ι → Bool) :=
  total l (fun j => error (W j) (pos j) (bits j))

variable [LE α] [LT α] [IsLinearOrder α] [LawfulOrderLT α] [OrderedRing α]

/-- The lists need not be in order. dv and dc count the numbers of steps
from the origin and the selected label, respectively, minus one. -/
structure Layout (rows rest left right : List ι) (W : ι → Row α)
    (pos : ι → α) (j t y : ι) (dv dc : ι → Nat) (z : α) : Prop where
  distinct : rows.Nodup
  partition : rows.Perm (j :: t :: y :: rest)
  sides : rest.Perm (left ++ right)
  high : W j = ⟨2, 0, 0⟩
  low : W t = ⟨0, 0, 0⟩
  offsets : -1/40 ≤ z ∧ z ≤ 1/40
  vn : ((y :: rest).map dv).Nodup
  positions : ∀ i ∈ y :: rest, pos i = (dv i : α)+1
  ln : (left.map dc).Nodup
  rn : (right.map dc).Nodup
  distances : ∀ i ∈ rest,
    pos y - pos i = (dc i : α)+1 ∨ pos i - pos y = (dc i : α)+1

variable [DecidableEq ι]

def truth (E : Exp α) (rows : List ι) (W : ι → Row α) (pos : ι → α)
    (y t : ι) (z : α) (change : ι → α) : α :=
  Template.gradient E rows (fun i => eval (W i) (pos y) z + change i)
    (fun i => (W i).w0) y t

/-- A single quadratic measurement suffices for all compatible queries.
Setting change to zero gives the actual decision. Changing the own logit
by three units can reverse it even with simultaneous changes elsewhere. -/
def Challenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (rows rest left right : List ι) (W : ι → Row α)
      (pos : ι → α) (bits : ι → Bool) (j t y : ι) (dv dc : ι → Nat) (z : α),
    Layout rows rest left right W pos j t y dv dc z →
    budget (y :: rest) W pos bits ≤ 1/16 →
    ∀ (change : ι → α) (flag : Bool),
      change j = 0 → change t = 0 → (∀ i ∈ rest, change i ≤ 3) →
      base (bits y) + change y = base flag →
      let S := truth E rows W pos y t z change
      (flag = true → 1/4 < S) ∧ (flag = false → S < 1/4)

end DecisionCertificates.StrictCutoff.Curve
