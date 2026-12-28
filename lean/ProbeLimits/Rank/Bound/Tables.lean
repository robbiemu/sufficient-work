module

public import ProbeLimits.Rank.Bound.Cached
public import ProbeLimits.Rank.Bound.Marks.Rows
public import ProbeLimits.Rank.Bound.Candidates
public import ProbeLimits.Rank.Bound.Verify
public meta import ProbeLimits.Rank.Bound.Cached
public meta import ProbeLimits.Rank.Bound.Marks.Rows
public meta import ProbeLimits.Rank.Bound.Candidates
import Mathlib.Tactic.Eval

/-! Candidate values for the two recursions. Each table is checked independently
against the inequalities in the proof. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Grid

set_option maxRecDepth 32768 in
set_option maxHeartbeats 20000000 in
def graphData : Data := eval% graphCandidates light avoid

set_option maxRecDepth 32768 in
set_option maxHeartbeats 20000000 in
def positionData : Data := eval% positionCandidates hit marked graphData

end ProbeLimits.Rank.Bound
