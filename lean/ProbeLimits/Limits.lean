module

public import ProbeLimits.FullPanels
public import ProbeLimits.Rank
public import ProbeLimits.Rank.Diagnostic.Tree
public import ProbeLimits.Rank.Diagnostic.Converse

/-! The four minima of Theorem 1, with the public observations, distinct-query
cost, adaptive rules and per-panel risk stated in the diagnostic games. -/

public section

namespace ProbeLimits

open MeasureTheory

namespace Rank.Diagnostic

theorem minimum_cap :
    IsLeast {b | Attainable b} 14 := by
  constructor
  · exact fun _ _ _ _ p ↦ ⟨Rank.Draw,sampleSpace,law,probability,diagnostic p,sufficient Bound.upperCertificate p⟩
  intro b possible
  obtain ⟨Ω,m,μ,prob,rule,meets⟩ := possible (Fin 4) (Fin 2) readout
  let : IsProbabilityMeasure μ := prob
  by_contra! small
  obtain ⟨_,_,_,marks,bad,price⟩ :=
    known_order_cap μ (frozen rule) (frozen_cap meets small)
      (frozen_perfect meets) (frozen_meas meets)
  exact price.not_ge (frozen_safe meets marks bad)

end Rank.Diagnostic

/-- Worst-case distinct probes, in the order of the manuscript table. The
ranking game requires perfect-order approval. For the other three games every
perfect set must pass on the corresponding target's domain. -/
theorem sharp_probe_limits :
    IsLeast {b | Rank.Diagnostic.Attainable b} 14 ∧
    IsLeast {b | FullPanels.Attainable .recall b} 31 ∧
    IsLeast {b | FullPanels.Attainable .exactSet b} 62 ∧
    IsLeast {b | FullPanels.Attainable .direction b} 62 :=
  ⟨Rank.Diagnostic.minimum_cap, FullPanels.sharp_set_direction_caps⟩

end ProbeLimits
