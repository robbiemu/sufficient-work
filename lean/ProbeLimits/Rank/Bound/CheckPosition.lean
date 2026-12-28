module

public import ProbeLimits.Rank.Bound.Tables
import Mathlib.Tactic.FinCases

/-! All position blocks, including both pivot sides, checked by kernel reduction. -/

public section

namespace ProbeLimits.Rank.Bound

open Grid

set_option maxRecDepth 4096
set_option maxHeartbeats 1000000000

theorem position_value : r positionData 0 0 505 63 = 13987277527518 := by decide +kernel

theorem position_ceiling : r positionData 0 0 505 63 * 10000000000 ≤ 496927925 * unit := by
  decide +kernel

theorem position_all (h : Fin 17) (i : Fin 9) (k : Fin 8) :
    positionBlock hit marked graphData positionData h i k = true := by
  fin_cases h <;> fin_cases i <;> fin_cases k <;> decide +kernel

end ProbeLimits.Rank.Bound
