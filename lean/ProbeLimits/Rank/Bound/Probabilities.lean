module

public import ProbeLimits.Rank.Bound.HalfCache
public meta import ProbeLimits.Rank.Bound.HalfCache
import Mathlib.Tactic.Eval
import Mathlib.Tactic.FinCases

/-! Speed up the two-half computation by sharing the checked one-half terms.
The fallback outside the cache means each identity holds on all natural numbers. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

open Grid

namespace Cache

def lookup (i u s : ℕ) := if i < 17 ∧ u < 33 ∧ s < 8 then half i u s else Odds.avoidHalf i u s

theorem lookup_eq : lookup = Odds.avoidHalf := by
  funext i u s
  unfold lookup
  split
  · next h =>
    have good := half_exact ⟨i,h.1⟩ ⟨u,h.2.1⟩
    rw [halfCheck,List.all_eq_true] at good
    exact eq_of_beq (good s (List.mem_range.mpr h.2.2))
  · rfl

def neighbors (i j d s : ℕ) :=
  Odds.maxBefore (fun t ↦
    if d - t ≤ 32 - j then
      Odds.ceiling (lookup (i + 1) t (s - 1) * lookup j (d - t) s) unit
    else 0) (min d (31 - i) + 1)

theorem neighbors_eq : neighbors = Odds.neighbors := by
  funext i j d s
  rw [neighbors,lookup_eq]
  rfl

def incl : ℕ := eval% packFirst 8 fun s ↦ if s = 0 then 0 else Odds.light s
def pivot : ℕ := eval% packFirst 16 Odds.pivot

theorem incl_exact (s : Fin 8) : 0 < s.val → digit incl s = Odds.light s := by
  fin_cases s <;> decide +kernel

theorem pivot_exact (i : Fin 16) : digit pivot i = Odds.pivot i := by
  fin_cases i <;> decide +kernel

def joint (i j d : ℕ) :=
  Odds.ceiling (digit pivot i * neighbors i j d 7) unit

def avoidances : List ℕ := eval% (List.range 8).map fun s ↦
  packFirst 64 fun d ↦ neighbors 0 0 d s

def joints : Data := eval% (List.range 16).map fun i ↦
  (List.range (16-i)).map fun j ↦ packFirst 64 (joint i j)

def testAvoid (s : Fin 8) := (List.range 64).all fun d ↦
  digit (avoidances[s.val]?.getD 0) d == neighbors 0 0 d s.val

def testHit (i j : Fin 16) := if 15 < i.val+j.val then true else
  (List.range 64).all fun d ↦ digit (column joints i j) d == joint i j d

set_option maxHeartbeats 5000000 in
theorem avoid_exact (s : Fin 8) : testAvoid s = true := by
  fin_cases s <;> decide +kernel

set_option maxHeartbeats 50000000 in
theorem joint_exact (i j : Fin 16) : testHit i j = true := by
  fin_cases i <;> fin_cases j <;> decide +kernel

end Cache

end ProbeLimits.Rank.Bound
