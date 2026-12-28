module

public import Pilot.Boundary

@[expose] public section

namespace Pilot.Examples

/-- Full word IOIO. At zero reversals, three of four subset pairs pass.
Each pair has six preimages among the 24 permutations. -/
theorem tiny :
    passes inversions [0,2] [1,3] 1 1 0 = 3 ∧ draws 2 2 1 1 = 4 ∧
    approved [0,2] [1,3] 1 1 0 = 18 ∧ (orders [0,2,1,3]).length = 24 := by
  decide

/-- Two beats by the first outsider, one by the second. -/
theorem different_at_two :
    area [1,3] [0,2] = 2 ∧ inversions [1,3] [0,2] = 3 := by
  decide

/-- The 64 full ranks form blocks of lengths 11, 5, 5 and 43. -/
theorem four_blocks :
    worstIn 16 5 = List.range 11 ++ List.range' 16 5 ∧
    worstOut 16 48 5 = List.range' 11 5 ++ List.range' 21 43 := by
  decide

/-- A particular 32-probe draw passes on the extremal bad panel. -/
theorem false_assurance :
    List.range 10 ∈ samples (worstIn 16 5) 10 ∧
    List.range' 21 22 ∈ samples (worstOut 16 48 5) 22 ∧
    inversions (List.range 10) (List.range' 21 22) = 0 := by
  rw [mem_samples, mem_samples]
  decide

/-- With 32 candidates, even a clean pilot exceeds the five percent risk level. -/
theorem no_gate (a : Nat) : draws 8 24 5 11 < 20 * lowerTail 8 24 3 5 11 a :=
  Nat.lt_of_lt_of_le (show draws 8 24 5 11 < 20 * lowerTail 8 24 3 5 11 0 by decide)
    (Nat.mul_le_mul_left _ (lowerTail_mono 8 24 3 5 11 (Nat.zero_le a)))

theorem larger :
    20 * lowerTail 32 96 9 17 47 7 ≤ draws 32 96 17 47 ∧
    draws 32 96 17 47 < 20 * lowerTail 32 96 9 17 47 8 := by
  decide

end Pilot.Examples
