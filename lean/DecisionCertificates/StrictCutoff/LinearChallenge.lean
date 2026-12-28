module

public import DecisionCertificates.Prefix.Residual

/-! A scalar linear read on the free rational coordinates returns a dot
product. All other head entries are fixed. Their contributions can be added
as known offsets. The score-specific obligation is `Flips`. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Linear

open Prefix.Coefficients

variable {n : Nat}

/-- Index the labels claimed on one run by Fin n. Each has a free coordinate,
an orientation and a positive step size. Even the worst simultaneous changes
of the other coordinates in this box cannot prevent the indicated flip. -/
def Flips (z : Vec n) (f : Vec n → Fin n → Bool) (σ L : Vec n) : Prop :=
  ∀ i, (σ i = 1 ∨ σ i = -1) ∧ 0 < L i ∧
    ∀ v : Vec n, (∀ j, (v j).abs ≤ 1) → v i = σ i →
      f (fun j => z j + L i * v j) i ≠ f z i

/-- The transcript or output t uses k adaptive reads on input z. Only the
continuation reached on z has to satisfy the remaining budget. Branches
off this path may stop earlier or later. -/
inductive Reads {α : Type} (z : Vec n) : Nat → (Vec n → α) → Prop where
  | stop (a : α) : Reads z 0 (fun _ => a)
  | step {k : Nat} (q : Vec n) (next : Rat → Vec n → α)
      (rest : Reads z k (next (dot q z))) :
      Reads z (k + 1) (fun x => next (dot q x) x)

/-- Fix the successful labels on the run at z. Soundness on the same
transcript forces at least one scalar read per such label. -/
def Challenge : Prop :=
  ∀ {n k : Nat} {α : Type} {z : Vec n} {f : Vec n → Fin n → Bool}
      {σ L : Vec n} {t : Vec n → α},
    Flips z f σ L → Reads z k t → (∀ x, t x = t z → f x = f z) → n ≤ k

end DecisionCertificates.StrictCutoff.Linear
