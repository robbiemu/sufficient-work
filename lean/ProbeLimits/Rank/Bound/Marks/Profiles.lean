module

public import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import Lean.Elab.Term

/-! Cached scalar maxima for the center-out scans. ReplayScan checks these
literals independently of their use by the two-half convolution. -/

namespace ProbeLimits.Rank.Bound.Marks

open Lean

local elab "profileLiteral% " d:num : term => return toExpr (profile d.getNat)

@[expose] public noncomputable def cachedProfile : ℕ → Profile
  | 0 => profileLiteral% 0
  | 1 => profileLiteral% 1
  | 2 => profileLiteral% 2
  | 3 => profileLiteral% 3
  | 4 => profileLiteral% 4
  | 5 => profileLiteral% 5
  | 6 => profileLiteral% 6
  | 7 => profileLiteral% 7
  | 8 => profileLiteral% 8
  | 9 => profileLiteral% 9
  | 10 => profileLiteral% 10
  | 11 => profileLiteral% 11
  | 12 => profileLiteral% 12
  | 13 => profileLiteral% 13
  | 14 => profileLiteral% 14
  | 15 => profileLiteral% 15
  | 16 => profileLiteral% 16
  | _ => []

end ProbeLimits.Rank.Bound.Marks
