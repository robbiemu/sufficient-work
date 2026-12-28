module

public import ProbeLimits.Rank.LowerProof.Minimum

/-! Complete lower census for the thirteen-probe argument. -/

@[expose] public section

namespace ProbeLimits.Rank

/-- The five class counts and the weighted lower bound hold for every
bounded eight-bin histogram using exactly thirteen probes. -/
theorem lowerCensus : LowerCensus where
  class_counts := LowerProof.class_counts
  minimum n hn hs := by
    rw [← LowerProof.packedMass_eq n hn]
    exact LowerProof.checkSlices_sound LowerProof.allSlices n hn hs

end ProbeLimits.Rank
