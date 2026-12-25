module

public import DecisionCertificates.StrictCutoff.LabelChallenge

/-! Keep all class positions fixed. The candidate feature is
(1, u, u² + z), where u may vary on a closed interval around pos s. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Curve.Jitter

open Lean.Grind Mass

def Near {α : Type} [Field α] [LE α] (u s : α) : Prop :=
  -1/4096 ≤ u - s ∧ u - s ≤ 1/4096

/-- Both endpoints of the neighborhood and both signs of the z offset
are included. The extra 3/4096 in the logit changes lets the rational
panel use the original step 3 / pos s even when u differs from pos s. -/
def Challenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (rows rest left right : List ι) (W : ι → Row α)
      (pos : ι → α) (bits : ι → Bool) (j t s : ι) (dv dc : ι → Nat) (u z : α),
    Layout rows rest left right W pos j t s dv dc z →
    budget (s :: rest) W pos bits ≤ 1/16 →
    Near u (pos s) →
    ∀ (change : ι → α) (flag : Bool),
      change j = 0 → change t = 0 → (∀ i ∈ rest, change i ≤ 3 + 3/4096) →
      (-3/4096 ≤ base (bits s) + change s - base flag ∧
        base (bits s) + change s - base flag ≤ 3/4096) →
      Label.Separated (Label.truthAt E rows W t u z change) j t (s :: rest) flag

end DecisionCertificates.StrictCutoff.Curve.Jitter
