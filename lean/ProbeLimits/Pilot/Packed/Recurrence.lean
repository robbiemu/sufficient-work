module

public import ProbeLimits.Pilot.Hinge
public import ProbeLimits.Pilot.Packed.Advance

/-! Pointwise correspondence to both branches of the manuscript recurrence.
No complete graph or subset enumeration is needed to evaluate a row. -/

@[expose] public section

namespace ProbeLimits.Pilot

theorem B_bound (n m j r : ℕ) : B n m j r ≤ r * 2^n := by
  induction n generalizing m j r with
  | zero => rw [B]; split <;> simp
  | succ n ih =>
    have hi : B n (m-n) (j-1) (r-(j-1)) ≤ r * 2^n :=
      (ih ..).trans (Nat.mul_le_mul_right _ (Nat.sub_le ..))
    rw [B,step, Nat.pow_succ, ← Nat.mul_assoc, Nat.mul_two]
    refine max_le ?_ ?_
    · exact Nat.add_le_add (ih ..) (by split; exact Nat.zero_le _; exact ih ..)
    · split
      · exact Nat.add_le_add (ih ..) (by split; exact Nat.zero_le _; exact hi)
      · exact Nat.zero_le _

@[simp] theorem B_radius_zero (n m j : ℕ) : B n m j 0 = 0 :=
  Nat.eq_zero_of_le_zero (by simpa only [Nat.zero_mul] using B_bound n m j 0)

namespace Packed

attribute [local irreducible] mask first advance B

def row : ℕ → ℕ → ℕ
  | 0,j => if j = 0 then first else 0
  | n+1,j => advance n j (row n j) (if j = 0 then 0 else row n (j-1))

def Represents (n j x : ℕ) : Prop :=
  ∀ i, cell x i = if active i then B n (i%570) j (i/570) else 0

variable {n j x i : ℕ}

theorem Represents.ready (h : Represents n j x) (hn : n < 64) : Ready x := by
  intro k
  rw [h]
  split
  · next hk =>
    exact ⟨(B_bound ..).trans (Nat.mul_le_mul hk.1
      (Nat.pow_le_pow_right (by decide) (show n ≤ 63 by omega))), fun h' ↦ (h' hk).elim⟩
  · simp

/-- The padding is longer than an edge shift. If the current edge count
is too small, any apparent predecessor is either absent or in the padding. -/
theorem Represents.shifted (h : Represents n j x) (hn : n < 64) (hi : active i) (a : ℕ) :
    cell (shift x (n+570*a)) i =
    if n ≤ i%570 then B n (i%570-n) j (i/570-a) else 0 := by
  rw [cell_shift,h]
  unfold active at *
  split
  · split
    · next h₁ h₂ =>
      have h₃ : n ≤ i%570 := by omega
      rw [ite_eq_left h₃, show (i-(n+570*a))%570 = i%570-n by omega,
        show (i-(n+570*a))/570 = i/570-a by omega]
    · next h₁ h₂ => rw [ite_eq_right (show ¬ n ≤ i%570 by omega)]
  · split
    · rw [show i/570-a = 0 by omega, B_radius_zero]
    · rfl

theorem row_spec (n : ℕ) (hn : n ≤ 64) (j : ℕ) : Represents n j (row n j) := by
  induction n generalizing j with
  | zero =>
    intro i
    rw [row]
    split
    · rw [first_cell,B]
      unfold active
      split_ifs <;> omega
    · rw [zero_cell,B]
      split_ifs <;> omega
  | succ n ih =>
    intro i
    have lt : n < 64 := hn
    have prev := ih (Nat.le_of_lt lt)
    have ry : Ready (if j = 0 then 0 else row n (j-1)) := by
      split
      · exact empty_ready
      · exact (prev _).ready lt
    rw [row,advance_cell ((prev j).ready lt) ry]
    by_cases hi : active i
    · have sx := (prev j).shifted lt hi 0
      simp only [Nat.mul_zero,Nat.add_zero,Nat.sub_zero] at sx
      rw [ite_eq_left hi,ite_eq_left hi,prev j,ite_eq_left hi,sx,B,step]
      by_cases hj : j = 0
      · simp only [hj,ite_eq_left,zero_cell,shift,Nat.zero_shiftLeft,Nat.add_zero]
      · rw [ite_eq_right hj,prev (j-1),ite_eq_left hi,(prev (j-1)).shifted lt hi (j-1)]
        split_ifs <;> simp_all only [Nat.add_zero]
    · simp only [ite_eq_right hi]

end Packed
end ProbeLimits.Pilot
