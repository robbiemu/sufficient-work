module

public import ProbeLimits.Rank.Adaptive
public import ProbeLimits.FullPanels.Rule

/-! Ranking in the same oracle game as the set and direction targets. A rank is a
position, so the full permutation below is relative to the observed order. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Diagnostic

open Finset MeasureTheory

open FullPanels Neighbors

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def order (readout : κ ↪ ι) (p : Panel ι) : Equiv.Perm Row :=
  ((p.observations readout).readoutRank readout).symm.trans p.fullRank

/-- A diagnostic sees the same readout vectors, query, lengths and public priorities
as in the set game. Its compulsory approvals here are identical orders. -/
structure Meets {Ω : Type*} [MeasurableSpace Ω] (readout : κ ↪ ι) (μ : Measure Ω)
    (rule : RuleOn Ω ι κ) (b : ℕ) : Prop where
  capped : ∀ p : Panel ι, p.Valid readout → ∀ seed,
    (FullPanels.queried (rule seed (p.observations readout)) p.rows).card ≤ b
  measurable : ∀ p : Panel ι, p.Valid readout → MeasurableSet (approvals readout rule p)
  perfect : ∀ p : Panel ι, p.Valid readout → p.fullRank = (p.observations readout).readoutRank readout →
    μ.real (approvals readout rule p) = 1
  safe : ∀ p : Panel ι, p.Valid readout → kendall (order readout p) < 1/2 →
    μ.real (approvals readout rule p) ≤ 1/20

def AttainableOn (readout : κ ↪ ι) (b : ℕ) : Prop :=
  ∃ (Ω : Type) (m : MeasurableSpace Ω) (μ : @Measure Ω m),
    IsProbabilityMeasure μ ∧ ∃ rule : RuleOn Ω ι κ, Meets readout μ rule b

def Attainable (b : ℕ) : Prop :=
  ∀ (ι κ : Type) [Fintype ι] [Fintype κ] (readout : κ ↪ ι), AttainableOn readout b

end ProbeLimits.Rank.Diagnostic
