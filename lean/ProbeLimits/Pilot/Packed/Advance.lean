module

public import ProbeLimits.Pilot.Packed.Layout

/-! Parallel evaluation of one sample size. In the universal branch the
edge count shifts by n. The radius shifts by j−1 on inclusion only.
Masking removes both the unused slots and radii beyond the table. -/

@[expose] public section

namespace ProbeLimits.Pilot.Packed

attribute [local irreducible] mask

def advance (n j x y : ℕ) : ℕ :=
  maximum mask (x + y)
    ((shift x n + shift y (n + 570*(j-1))) &&& (mask * low))

/-- An input to any of the 64 steps has at most 63 vertices. -/
def Ready (x : ℕ) : Prop :=
  ∀ i, cell x i ≤ 61 * 2^63 ∧ (¬ active i → cell x i = 0)

theorem empty_ready : Ready 0 := fun i ↦ by simp

private theorem shift_bound {x : ℕ} (hx : Ready x) (n i : ℕ) :
    cell (shift x n) i ≤ 61 * 2^63 := by
  rw [cell_shift]
  split
  · exact (hx _).1
  · exact Nat.zero_le _

private theorem masked_sum {x y : ℕ} (hx : Ready x) (hy : Ready y) (a b i : ℕ) :
    cell ((shift x a + shift y b) &&& (mask * low)) i =
      if active i then cell (shift x a) i + cell (shift y b) i else 0 := by
  have hi (k) : cell (shift x a) k + cell (shift y b) k < 2^71 :=
    Nat.lt_of_le_of_lt (Nat.add_le_add (shift_bound hx _ _) (shift_bound hy _ _)) (by decide)
  rw [cell_and,cell_add (fun k ↦ Nat.lt_trans (hi k) (by decide : 2^71 < base)),
      marked_product marks (by decide),mask_cell]
  split
  · rw [Nat.one_mul]
    exact Nat.and_two_pow_sub_one_of_lt_two_pow (hi _)
  · rw [Nat.zero_mul,Nat.and_zero]

theorem advance_cell {x y : ℕ} (hx : Ready x) (hy : Ready y) (n j i : ℕ) :
    cell (advance n j x y) i =
    if active i then max (cell x i + cell y i)
      (cell (shift x n) i + cell (shift y (n + 570*(j-1))) i) else 0 := by
  have sum (k) : cell x k + cell y k < base :=
    Nat.lt_of_le_of_lt (Nat.add_le_add (hx k).1 (hy k).1) (by decide)
  have fx : Fits mask (x+y) := by
    intro k
    rw [cell_add sum,mask_cell]
    split
    · rw [Nat.one_mul]
      exact Nat.le_trans (Nat.add_le_add (hx k).1 (hy k).1) (by decide)
    · next h => simp [(hx k).2 h,(hy k).2 h]
  have fy (a b) : Fits mask ((shift x a + shift y b) &&& (mask * low)) := by
    intro k
    rw [masked_sum hx hy,mask_cell]
    split
    · rw [Nat.one_mul]
      exact Nat.le_trans (Nat.add_le_add (shift_bound hx _ _) (shift_bound hy _ _)) (by decide)
    · exact Nat.zero_le _
  rw [advance,maximum_cell marks fx (fy n (n + 570*(j-1))),cell_add sum,masked_sum hx hy]
  split
  · rfl
  · next h => simp [(hx i).2 h,(hy i).2 h]

end ProbeLimits.Pilot.Packed
