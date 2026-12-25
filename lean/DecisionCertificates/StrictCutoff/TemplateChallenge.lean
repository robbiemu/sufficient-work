module

public import DecisionCertificates.StrictCutoff.MeanChallenge

/-! A family of two-sided decisions for the output-gradient inner product.
The class list has a distinguished high row j, validation label t, candidate
label y and arbitrary remaining rows. Both probabilities are softmaxes.
All statements use the exact field cutoff 1/4 and feature inner product 1. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Template

open Std Lean.Grind Signs Mass Mean

variable {ι α : Type} [Field α] [LE α]

/-- The unit multiplier leaves the candidate masses unchanged. -/
def gradient [DecidableEq ι] (E : Exp α) (rows : List ι) (a b : ι → α) (y t : ι) : α :=
  gradientScore rows (masses E a) (masses E b) (fun _ => 1) y t 1

/-- The validation mass budget includes y. The candidate budget excludes
y and is needed only for acceptance. A strict inequality in either
conclusion also rules out a score tie when the certificate applies. -/
def Challenge (ι α : Type) [DecidableEq ι] [Field α] [LE α] [LT α] : Prop :=
  ∀ (E : Exp α) (rows rest : List ι) (a b : ι → α) (j t y : ι),
    rows.Nodup → rows.Perm (j :: t :: y :: rest) →
    a j = 2 → a t = 0 → b j = 2 → b t = 0 →
    total (y :: rest) (masses E b) ≤ 1/6 →
    let truth := gradient E rows a b y t
    (7/2 ≤ a y → truth < 1/4) ∧
    (a y ≤ 3/2 → total rest (masses E a) ≤ 2 → 1/4 < truth)

end DecisionCertificates.StrictCutoff.Template
