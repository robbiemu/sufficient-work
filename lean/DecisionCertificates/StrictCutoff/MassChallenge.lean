module

public import DecisionCertificates.StrictCutoff.MassAlgebra

/-! A scalar call of `masses` in scripts/tc_strict_dot.cpp. The function r
models rounding after each displayed operation in the given order. A caller
must justify the span guard, scaling and local rounding hypotheses. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

attribute [local instance 100] Semiring.natCast

def tolerance (α : Type) [Field α] : α := 1 / 274877906944

def argument (r : α → α) (m z : α) : α := r (r (m-z) / 512)

/-- m and low are the row maximum and minimum. The guard is on a rounded
span. Scaling the rounded nonnegative difference by 2⁻⁹ is exact. -/
structure Guarded (r : α → α) (m low z : α) : Prop where
  min : low ≤ z
  max : z ≤ m
  mono : r (m-z) ≤ r (m-low)
  span : r (m-low) ≤ 256
  subtract : Rounded r (m-z)
  scale : argument r m z = r (m-z) / 512

/-- `horner r a k n` has n iterations. The outermost denominator is k+1,
so call (0,16) evaluates denominators from 16 down to 1. -/
def horner (r : α → α) (a : α) (k : Nat) : Nat → α
  | 0 => 1
  | n+1 =>
    let p := horner r a (k+1) n
    let t := r (a / ((k+1 : Nat) : α))
    r (1 + r (t*p))

def HornerSteps (r : α → α) (a : α) (k : Nat) : Nat → Prop
  | 0 => True
  | n+1 =>
    let p := horner r a (k+1) n
    let t := r (a / ((k+1 : Nat) : α))
    HornerSteps r a (k+1) n ∧ Rounded r (a / ((k+1 : Nat) : α)) ∧
      Rounded r (t*p) ∧ Rounded r (1 + r (t*p))

def squares (r : α → α) (z : α) : Nat → α
  | 0 => z
  | n+1 => let p := squares r z n; r (p*p)

def SquareSteps (r : α → α) (z : α) : Nat → Prop
  | 0 => True
  | n+1 =>
    let p := squares r z n
    SquareSteps r z n ∧ Rounded r (p*p)

structure KernelSteps (r : α → α) (a : α) : Prop where
  polynomial : HornerSteps r a 0 16
  reciprocal : Rounded r (1 / horner r a 0 16)
  squaring : SquareSteps r (r (1 / horner r a 0 16)) 9

def mass (r : α → α) (m z : α) : α :=
  let a := argument r m z
  let p := horner r a 0 16
  squares r (r (1 / p)) 9

/-- The first two error bounds use the computed logit z and its own row
anchor m. An enclosure of an exact logit x adds radius in the exponent.
Equality in the guard and either logit enclosure endpoint is allowed. -/
def Challenge (α : Type) [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (r : α → α) (m low z : α),
    Guarded r m low z → KernelSteps r (argument r m z) →
    let value := mass r m z
    let exact := E.exp (z-m)
    0 < value ∧
    value < exact * (1 + tolerance α) ∧
    exact < value * (1 + tolerance α) ∧
    ∀ x radius, x ≤ z + radius → z ≤ x + radius →
      Near E value (E.exp (x-m)) (tolerance α + radius)

end DecisionCertificates.StrictCutoff.Mass
