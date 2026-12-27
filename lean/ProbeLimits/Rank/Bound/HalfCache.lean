module

public import ProbeLimits.Rank.Bound.Odds.Values
public meta import ProbeLimits.Rank.Bound.Odds.Values
public import ProbeLimits.Rank.Bound.Units
public meta import ProbeLimits.Rank.Bound.Units
import Mathlib.Tactic.Eval
import Mathlib.Tactic.FinCases

/-! Finite cache of single-half probabilities. Evaluate proposed values at elaboration,
then recheck them against the elementary coefficients by kernel reduction. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

open Grid

namespace Cache

def packFirst (n : ℕ) (f : ℕ → ℕ) := pack ((List.range n).map f).toArray

def halfRows : Data := eval% (List.range 17).map fun i ↦
  (List.range 33).map fun u ↦ packFirst 8 (Odds.avoidHalf i u)

def half (i u s : ℕ) := digit (column halfRows i u) s

def halfCheck (i : Fin 17) (u : Fin 33) :=
  (List.range 8).all fun s ↦ half i u s == Odds.avoidHalf i u s

set_option maxHeartbeats 10000000 in
theorem half_exact (i : Fin 17) (u : Fin 33) : halfCheck i u = true := by
  fin_cases i <;> fin_cases u <;> decide +kernel

end Cache

end ProbeLimits.Rank.Bound
