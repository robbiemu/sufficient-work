module

public import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import ProbeLimits.Rank.Bound.Marks.Arithmetic
public meta import Lean.Elab.Term

/-! Materialize the 81 position rows as numerals so the global recurrence can look
one up without rescanning either half. The accompanying kernel equalities check
the numerals against the integer definitions. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

local elab "positionRows%" : term => return Lean.toExpr (buildRows profiles)

def positionRows : List (List ℕ) := positionRows%

def packedRow (i j : ℕ) := entry 0 (entry [] positionRows i) (j-i)

end ProbeLimits.Rank.Bound.Marks

namespace ProbeLimits.Rank.Bound

def marked (i j m : ℕ) :=
  ((Marks.packedRow (min i j) (max i j)) >>> (128*m)) % (2^128)

end ProbeLimits.Rank.Bound
