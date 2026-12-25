module

/-!
The threshold is one value in the score order, shared by both comparisons.
Decode a stored cutoff once, without rounding it to the fast kernel's precision.
Use `none` when a producer cannot report finite endpoints in that order.
-/

@[expose] public section

namespace DecisionCertificates.StrictCutoff

variable {α : Type} [LE α] [LT α]

/-- Missing and reversed reports never authorize a decision. -/
def Encloses (score : α) : Option (α × α) → Prop
  | none => True
  | some (lo, hi) => lo ≤ hi → lo ≤ score ∧ score ≤ hi

def NeedsExact (τ : α) : Option (α × α) → Prop
  | none => True
  | some (lo, hi) => ¬ lo ≤ hi ∨ (lo ≤ τ ∧ τ < hi)

variable [DecidableLE α] [DecidableLT α]

/-- The repository uses strict acceptance. An upper endpoint at the cutoff rejects. -/
def screen (τ : α) : Option (α × α) → Option Bool
  | none => none
  | some (lo, hi) =>
    if lo ≤ hi then
      if τ < lo then some true else if hi ≤ τ then some false else none
    else none

/-- The thunk is called only on the undecided branch. -/
def resolve (τ : α) (report : Option (α × α)) (fallback : Unit → Bool) : Bool :=
  match screen τ report with
  | some decision => decision
  | none => fallback ()

/-- Separate obligations for the enclosure producer and the exact scorer. -/
def Challenge (α : Type) [LE α] [LT α] [DecidableLE α] [DecidableLT α] : Prop :=
  ∀ (τ score : α) (report : Option (α × α)) (fallback : Unit → Bool),
    Encloses score report →
    (NeedsExact τ report → fallback () = decide (τ < score)) →
    (screen τ report = none ↔ NeedsExact τ report) ∧
    (∀ b, screen τ report = some b → b = decide (τ < score)) ∧
    resolve τ report fallback = decide (τ < score)

end DecisionCertificates.StrictCutoff
