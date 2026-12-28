module

public import ProbeLimits.Rank.LowerProof.Enumeration
import Mathlib.Tactic.FinCases

/-! Each slice checks the remaining five bin counts with exact natural-number
arithmetic. The 729 slices include empty slices when the prefix exceeds the
budget. -/

@[expose] public section

namespace ProbeLimits.Rank.LowerProof

set_option maxHeartbeats 10000000 in
theorem allSlices (a b c : Fin 9) : checkSlice a b c = true := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;> decide +kernel

/-- The minimum is attained by probing five rows in bin zero and all eight
rows in bin seven. -/
def attainingHistogram (j : Fin 8) : ℕ := if j = 0 then 5 else if j = 7 then 8 else 0

theorem minimum_attained : (∀ j, attainingHistogram j ≤ 8) ∧
    (∑ j, attainingHistogram j) = 13 ∧
    (∑ l, (markClass l).weight *
      coefficient (histogramPolynomial attainingHistogram) (markClass l)) = 231449819300 := by
  have hb : ∀ j, attainingHistogram j ≤ 8 := by decide +kernel
  refine ⟨hb, by decide +kernel, ?_⟩
  rw [← packedMass_eq _ hb]
  decide +kernel

end ProbeLimits.Rank.LowerProof
