module

public import DecisionCertificates.StrictCutoff.Challenge

public section

namespace DecisionCertificates.StrictCutoff

open Std

variable {α : Type} [LE α] [LT α] [DecidableLE α] [DecidableLT α]
  [IsLinearOrder α] [LawfulOrderLT α]

theorem fallback_iff (τ : α) (report : Option (α × α)) :
    screen τ report = none ↔ NeedsExact τ report := by
  match report with
  | none => exact iff_true_intro rfl
  | some (lo, hi) =>
    by_cases valid : lo ≤ hi
    · by_cases above : τ < lo
      · simp [screen, NeedsExact, valid, above, not_le_of_gt above]
      · simp [screen, NeedsExact, valid, above, not_lt.mp above, not_le]
    · simp [screen, NeedsExact, valid]

theorem early_correct (τ score : α) (report : Option (α × α))
    (bounds : Encloses score report) (b : Bool) (taken : screen τ report = some b) :
    b = decide (τ < score) := by
  match report with
  | none => contradiction
  | some (lo, hi) =>
    simp only [screen] at taken
    split at taken
    · next valid =>
      obtain ⟨left, right⟩ := bounds valid
      split at taken
      · next above =>
        rw [decide_eq_true (lt_of_lt_of_le above left)]
        exact (Option.some.inj taken).symm
      · split at taken
        · next below =>
          rw [decide_eq_false (not_lt_of_ge (le_trans right below))]
          exact (Option.some.inj taken).symm
        · contradiction
    · contradiction

/-- No sign restriction on the exact score or the cutoff. -/
theorem strictCutoff : Challenge α := by
  intro τ score report fallback bounds repair
  refine ⟨fallback_iff τ report, early_correct τ score report bounds, ?_⟩
  unfold resolve
  cases taken : screen τ report with
  | none => exact repair ((fallback_iff τ report).mp taken)
  | some b => exact early_correct τ score report bounds b taken

end DecisionCertificates.StrictCutoff
