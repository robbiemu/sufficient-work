module

/-!
One bit in each of three fields. The same weight value is used for two
products. The four equally likely source states, in order, are
(0,2,0), (1,4,0), (4,2,1), (4,2,2).
-/

@[expose] public section

open Std Lean.Grind

namespace WordBudget

structure Four (α : Type) where
  z : α
  l : α
  p : α
  q : α

structure Books (R : Type) where
  u : Bool → R
  v : Bool → R
  w : Bool → R

structure Encoding where
  u : Four Bool
  v : Four Bool
  w : Four Bool

inductive Access where
  | joint
  | separate

/-- Exactly the equal-observation restrictions for separate encoders. -/
def Encoding.allowed (e : Encoding) : Access → Prop
  | .joint => True
  | .separate => e.u.p = e.u.q ∧ e.v.z = e.v.p ∧ e.v.p = e.v.q ∧ e.w.z = e.w.l

variable {R : Type} [Field R]

def firstSum (b : Books R) (e : Encoding) : R :=
  (b.u e.u.z * b.v e.v.z)^2 +
  (b.u e.u.l * b.v e.v.l - 4)^2 +
  (b.u e.u.p * b.v e.v.p - 8)^2 +
  (b.u e.u.q * b.v e.v.q - 8)^2

def secondSum (b : Books R) (e : Encoding) : R :=
  (b.u e.u.z * b.w e.w.z)^2 +
  (b.u e.u.l * b.w e.w.l)^2 +
  (b.u e.u.p * b.w e.w.p - 4)^2 +
  (b.u e.u.q * b.w e.w.q - 8)^2

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Finite randomization over complete assignments. Books never change.
    Trivial endpoints are represented by the corresponding branch. -/
inductive Sums (b : Books R) (m : Access) : R → R → Prop
  | pure (e : Encoding) (h : e.allowed m) : Sums b m (firstSum b e) (secondSum b e)
  | mix {x y x' y' : R} (p : R) (hp : 0 < p) (hq : p < 1)
        (a : Sums b m x y) (c : Sums b m x' y') :
        Sums b m (p*x+(1-p)*x') (p*y+(1-p)*y')

/-- Expected squared losses under the uniform four-state law. -/
def Attains (m : Access) (x y : R) : Prop :=
  ∃ b : Books R, Sums b m (4*x) (4*y)

def Feasible (m : Access) (B x : R) : Prop :=
  ∃ y, Attains m x y ∧ y ≤ B

/-- The exact face at zero second loss, the infimum for every
    positive budget, and the exact threshold for its attainment. -/
structure Answer (m : Access) (cost cut : R) : Prop where
  nonneg : ∀ {B x : R}, Feasible m B x → 0 ≤ B ∧ 0 ≤ x
  zero : Feasible m 0 cost
  sharp : ∀ {x : R}, Feasible m 0 x → cost ≤ x
  approach : ∀ {B ε : R}, 0 < B → 0 < ε → ∃ x, Feasible m B x ∧ x < ε
  threshold : ∀ B : R, Feasible m B 0 ↔ cut ≤ B

/-- Main challenge. Losses include the probability factor 1/4. -/
def Challenge (R : Type) [Field R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R] : Prop :=
  Answer .separate (4 : R) 2 ∧ Answer .joint ((10 : R)/3) (4/3)

end WordBudget
