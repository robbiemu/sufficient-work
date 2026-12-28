module

public import ProbeLimits.Rank.Bound.CheckGraph
public import ProbeLimits.Rank.Bound.CheckPosition
public import ProbeLimits.Rank.Bound.Odds
public import ProbeLimits.Rank.Bound.Marks

/-! The two recurrences, now applied to the actual integer tables. -/

public section

namespace ProbeLimits.Rank.Bound

open Grid

theorem verified_graph : LocalCheck light avoid (f graphData) :=
  checked_local graph_all

theorem verified_positions : GlobalCheck hit marked (f graphData) (r positionData) :=
  checked_global (fun i j m ↦ marked_symm j i m) position_all position_ceiling

/-- The actual seven-by-seven law, with no numerical or comparison inputs. -/
theorem upperCertificate :
    UpperCertificate (13987277527518 / 281474976710656) := by
  have h := from_tables (checked_odds odds) marked_bound verified_graph verified_positions
  rw [position_value] at h
  have eq : rate 13987277527518 = 13987277527518 / 281474976710656 := by
    unfold rate unit
    norm_num
  exact eq ▸ h

end ProbeLimits.Rank.Bound
