module

public import ProbeLimits.Coverage.Game
public import ProbeLimits.Coverage.Averaging

/-! Reduce a family of actual gradient panels to a single decision tree per seed.
Even a supplied full order cannot distinguish these signings. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage

open Neighbors FullPanels MeasureTheory

variable {ι κ Ω : Type*} [Fintype ι] [Fintype κ] [MeasurableSpace Ω]

theorem cap_bound (r : κ ↪ ι) (p : Signs → Panel ι)
    (valid : ∀ s, Target.direction.Domain r (p s))
    (high : ∀ s ∈ layer 32, excellent r (p s))
    (low : ∀ s ∈ adjacent, ¬Target.direction.Passes r (p s))
    (public_eq : ∀ s t, (p s).observations r = (p t).observations r)
    (rank_eq : ∀ s t, (p s).fullRank = (p t).fullRank)
    (locality : ∀ s i j, j ≠ i → (p s).rows j = (p (flip i s)).rows j)
    {μ : Measure Ω} [IsProbabilityMeasure μ]
    {giveOrder requirePerfect : Bool} {rule : Rule Ω ι κ} {b : ℕ}
    (h : Meets r giveOrder requirePerfect μ rule b) : 64 ≤ b := by
  by_contra! cap
  let trees := tree r giveOrder rule (p ∅)
  let g := fun s ↦ (p s).rows
  have same (s : Signs) : trees = tree r giveOrder rule (p s) := by
    have hp : (p ∅).priority = (p s).priority :=
      congrArg Observations.priority (public_eq ∅ s)
    funext ω
    unfold trees tree
    rw [public_eq ∅ s, rank_eq ∅ s, hp]
  have events (s : Signs) : event g trees s = approved r giveOrder rule (p s) := by
    rw [same s]
    rfl
  have small (ω : Ω) (s : Signs) (_ : s ∈ layer 32) :
      (queried (trees ω) (g s)).card < 64 := by
    rw [same s]
    exact lt_of_le_of_lt (h.capped _ (valid s) ω) cap
  obtain ⟨s, hs, upper⟩ := one_panel μ g trees locality small
    (fun s _ ↦ (events s).symm ▸ h.measurable _ (valid s))
    (fun s hs ↦ by rw [events]; exact h.safe _ (valid s) (low s hs))
  rw [events] at upper
  have lower := h.covered _ (valid s) (high s hs)
  exact (by norm_num : (16:ℝ)/165 < 1/10).not_ge (lower.trans upper)

end ProbeLimits.Coverage
