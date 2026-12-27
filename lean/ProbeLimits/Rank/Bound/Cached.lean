module

public import ProbeLimits.Rank.Bound.Probabilities

/-! Outward-rounded odds, with transparent, verified caches for the fixed grid. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

open Grid Cache

def light (s : ℕ) := if 0 < s ∧ s < 8 then digit incl s else Odds.light s

def avoid (s d : ℕ) := if s < 8 ∧ d < 64 then digit (avoidances[s]?.getD 0) d else Odds.avoid s d

def hit (i j d : ℕ) := if i+j ≤ 15 ∧ d < 64 then digit (column joints i j) d else Odds.hit i j d

theorem light_eq : light = Odds.light := by
  funext s
  unfold light
  split
  · next h => exact incl_exact ⟨s,h.2⟩ h.1
  · rfl

theorem avoid_eq : avoid = Odds.avoid := by
  funext s d
  unfold avoid
  split
  · next h =>
    have good := avoid_exact ⟨s,h.1⟩
    rw [testAvoid,List.all_eq_true,neighbors_eq] at good
    exact eq_of_beq (good d (List.mem_range.mpr h.2))
  · rfl

theorem hit_eq : hit = Odds.hit := by
  funext i j d
  unfold hit
  split
  · next h =>
    have hi : i < 16 := by omega
    have good := joint_exact ⟨i,hi⟩ ⟨j,by omega⟩
    simp only [testHit,not_lt.mpr h.1,↓reduceIte,List.all_eq_true] at good
    have h' : digit (column joints i j) d = joint i j d :=
      eq_of_beq (good d (List.mem_range.mpr h.2))
    rw [h',joint,neighbors_eq,show digit pivot i = _ from pivot_exact ⟨i,hi⟩]
    rfl
  · rfl

theorem checked_odds (proof : Odds Odds.light Odds.avoid Odds.hit) : Odds light avoid hit := by
  rw [light_eq,avoid_eq,hit_eq]
  exact proof

end ProbeLimits.Rank.Bound
