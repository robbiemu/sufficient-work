module

public import ProbeLimits.Rank.Bound.Mass
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The unconditional two-pool law is exactly the sampler in the paper. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

theorem ticket_left (s : Finset Half) : ticket (s.map leftRow) = (subsetWeight s : ℚ) := by
  simp [ticket, prod_map, wt, slot_left, subsetWeight]

theorem ticket_right (s : Finset Half) : ticket (s.map rightRow) = (subsetWeight s : ℚ) := by
  simp [ticket, prod_map, wt, slot_right, subsetWeight]

theorem size_left : size left 7 = (halfMass : ℚ) := by
  rw [size,elem,left,powersetCard_map,sum_map,halfMass,Nat.cast_sum]
  exact sum_congr rfl fun i _ ↦ ticket_left i

theorem size_right : size right 7 = (halfMass : ℚ) := by
  rw [size,elem,right,powersetCard_map,sum_map,halfMass,Nat.cast_sum]
  exact sum_congr rfl fun i _ ↦ ticket_right i

theorem full_volume : volume left right 7 7 = ((halfMass ^ 2 : ℕ) : ℚ) := by
  rw [volume,size_left,size_right,Nat.cast_pow,pow_two]

theorem full_pass (e : Edges) : mass e left right 7 7 = (passMass e : ℚ) := by
  rw [mass,left,right,powersetCard_map,powersetCard_map,sum_map,passMass,sum_filter,
    draws,sum_product,Nat.cast_sum]
  refine sum_congr rfl fun x _ ↦ ?_
  rw [sum_map,Nat.cast_sum]
  refine sum_congr rfl fun y _ ↦ ?_
  change passed e (x.map leftRow) (y.map rightRow) =
    ((if independent e (positions (x,y)) then drawWeight (x,y) else 0 : ℕ) : ℚ)
  simp [positions, passed, ticket_left, ticket_right, drawWeight]
  split <;> simp_all

theorem risk_of_mass {r : ℚ} {e : Edges}
    (h : mass e left right 7 7 ≤ r * volume left right 7 7) : rankRisk e ≤ r := by
  apply (div_le_iff₀ _).2
  · simpa only [full_pass,full_volume] using h
  · exact_mod_cast pow_pos halfMass_pos 2

end ProbeLimits.Rank.Bound
