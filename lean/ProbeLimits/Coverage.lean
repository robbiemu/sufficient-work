module

public import ProbeLimits.Coverage.Obstruction
public import ProbeLimits.Coverage.Geometry

/-! The original direction criterion requires certainty on perfect sets.
Under the additional coverage promise, even public rankings leave the last
row necessary. A reader of all sixty-four rows works in all four games. -/

public section

namespace ProbeLimits.Coverage

/-- Ten percent approval on every defined panel whose centered cosine exceeds
0.999, with risk at most five percent on each panel below 0.8. The result
holds with or without a public full order and with or without perfect-set
completeness. Neither a geometric witness nor a numerical certificate is an input. -/
theorem sharp_coverage (giveOrder requirePerfect : Bool) :
    IsLeast {b | possible giveOrder requirePerfect b} 64 := by
  refine ⟨exact_solution giveOrder requirePerfect, ?_⟩
  intro b hb
  obtain ⟨Ω, m, μ, hμ, rule, h⟩ := hb (Fin 5) (Fin 2) Geometry.readout
  exact cap_bound Geometry.readout Geometry.instancePanel Geometry.valid Geometry.high
    Geometry.low Geometry.public_eq Geometry.rank_eq Geometry.locality h

end ProbeLimits.Coverage
