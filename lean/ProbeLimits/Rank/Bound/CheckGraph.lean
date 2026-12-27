module

public import ProbeLimits.Rank.Bound.Tables
import Mathlib.Tactic.FinCases

/-! All local graph states, with four comparison values from the archived replay. -/

public section

namespace ProbeLimits.Rank.Bound

open Grid

set_option maxRecDepth 4096
set_option maxHeartbeats 10000000

theorem graph_all (s k : Fin 8) : graphBlock light avoid graphData s k = true := by
  fin_cases s <;> fin_cases k <;> decide +kernel

theorem graph_reference : [16,22,32,63].map (f graphData 7 505) =
    [6697469576379, 8658667416993, 19270249994562, 71959581896760] := by
  decide +kernel

end ProbeLimits.Rank.Bound
