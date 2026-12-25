module

public import DecisionCertificates.StrictCutoff.CurveChallenge

/-! The selected position s determines the candidate feature. The
one-hot label y need not equal s and may be fixed for the entire batch. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Label

open Lean.Grind Mass

def truthAt {ι α : Type} [DecidableEq ι] [Field α] [LE α] (E : Exp α)
    (rows : List ι) (W : ι → Row α) (t : ι)
    (u z : α) (change : ι → α) (y : ι) : α :=
  Template.gradient E rows (fun i => eval (W i) u z + change i)
    (fun i => (W i).w0) y t

def truth {ι α : Type} [DecidableEq ι] [Field α] [LE α] (E : Exp α)
    (rows : List ι) (W : ι → Row α) (pos : ι → α) (s t : ι)
    (z : α) (change : ι → α) : ι → α :=
  truthAt E rows W t (pos s) z change

def Separated {ι α : Type} [Field α] [LE α] [LT α] (S : ι → α)
    (j t : ι) (ordinary : List ι) (flag : Bool) : Prop :=
  S j ≤ 0 ∧ 7/8 < S t ∧ ∀ y ∈ ordinary,
    (flag = true → 1/4 + 1/96 < S y) ∧ (flag = false → S y < 1/4 - 1/96)

/-- Uniform separation on the original input and on the shifted face.
Only ordinary labels follow the flag. The two special labels have
constant answers independent of the flag. -/
def Challenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (rows rest left right : List ι) (W : ι → Row α)
      (pos : ι → α) (bits : ι → Bool) (j t s : ι) (dv dc : ι → Nat) (z : α),
    Layout rows rest left right W pos j t s dv dc z →
    budget (s :: rest) W pos bits ≤ 1/16 →
    ∀ (change : ι → α) (flag : Bool),
      change j = 0 → change t = 0 → (∀ i ∈ rest, change i ≤ 3) →
      base (bits s) + change s = base flag →
      Separated (truth E rows W pos s t z change) j t (s :: rest) flag

end DecisionCertificates.StrictCutoff.Curve.Label
