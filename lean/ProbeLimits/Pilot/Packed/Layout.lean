module

public import ProbeLimits.Pilot.Packed.Selection

/-! A packed row stores a fixed vertex count and sample size.
Slot 570r + m holds the hinge at radius r with m edges. Between
successive radii 64 empty slots prevent an edge shift from wrapping. -/

@[expose] public section

namespace ProbeLimits.Pilot.Packed

def shift (x n : ℕ) := x <<< (72*n)

theorem cell_shift (x n i : ℕ) :
    cell (shift x n) i = if n ≤ i then cell x (i-n) else 0 := by
  have sh : shift x n = x * base^n := by rw [shift,Nat.shiftLeft_eq,Nat.pow_mul]; rfl
  rw [sh]
  by_cases h : n ≤ i
  · obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le h
    rw [ite_eq_left (by omega),Nat.add_sub_cancel_left]
    unfold cell
    rw [Nat.pow_add, Nat.mul_comm x, Nat.mul_div_mul_left _ _ (Nat.pow_pos positive)]
  · obtain ⟨k,hk⟩ := Nat.exists_eq_add_of_le (show i+1 ≤ n by omega)
    rw [ite_eq_right h]
    unfold cell
    rw [hk,Nat.add_assoc,Nat.pow_add,Nat.pow_add,Nat.pow_one,Nat.mul_comm x,
      Nat.mul_assoc (base^i),Nat.mul_div_cancel_left _ (Nat.pow_pos positive),
      Nat.mul_assoc, Nat.mul_mod_right]

def ones : ℕ → ℕ
  | 0 => 0
  | n+1 => shift (ones n) 1 + 1

private theorem ones_cell (n i : ℕ) : cell (ones n) i = if i < n then 1 else 0 := by
  induction n generalizing i with
  | zero => simp [ones]
  | succ n ih =>
    have sum (k) : cell (shift (ones n) 1) k + cell 1 k = if k < n+1 then 1 else 0 := by
      rw [cell_shift,ih,cell_small (by decide)]
      split_ifs <;> omega
    rw [ones,cell_add (fun k ↦ by rw [sum]; split <;> decide),sum]

def repeatBand : ℕ → ℕ
  | 0 => 0
  | n+1 => shift (repeatBand n) 570 + ones 506

private theorem band_cell (n i : ℕ) :
    cell (repeatBand n) i = if i / 570 < n ∧ i % 570 ≤ 505 then 1 else 0 := by
  induction n generalizing i with
  | zero => simp [repeatBand]
  | succ n ih =>
    have sum (k) : cell (shift (repeatBand n) 570) k + cell (ones 506) k =
        if k / 570 < n+1 ∧ k % 570 ≤ 505 then 1 else 0 := by
      rw [cell_shift, ih,ones_cell]
      split_ifs <;> omega
    rw [repeatBand,cell_add (fun k ↦ by rw [sum]; split <;> decide),sum]

def mask := repeatBand 62

abbrev active (i : ℕ) := i / 570 ≤ 61 ∧ i % 570 ≤ 505

theorem mask_cell (i : ℕ) : cell mask i = if active i then 1 else 0 := by
  rw [mask,band_cell]
  unfold active
  split_ifs <;> omega

theorem marks : Marks mask := by
  intro i
  rw [mask_cell]
  split <;> simp

def start : ℕ → ℕ
  | 0 => 0
  | n+1 => shift n (570*n) + start n

private theorem start_cell (n i : ℕ) (hn : n ≤ 62) :
    cell (start n) i = if i / 570 < n ∧ i % 570 = 0 then i / 570 else 0 := by
  induction n generalizing i with
  | zero => simp [start]
  | succ n ih =>
    have sum (k) : cell (shift n (570*n)) k + cell (start n) k =
        if k / 570 < n+1 ∧ k % 570 = 0 then k / 570 else 0 := by
      rw [cell_shift,cell_small (show n < base from
        Nat.lt_of_le_of_lt (show n ≤ 62 by omega) (by decide)),ih _ (by omega)]
      split_ifs <;> omega
    rw [start,cell_add (fun k ↦ by rw [sum]; unfold base; split <;> omega),sum]

def first := start 62

theorem first_cell (i : ℕ) :
    cell first i = if i / 570 ≤ 61 ∧ i % 570 = 0 then i / 570 else 0 := by
  rw [first,start_cell _ _ (by decide)]
  split_ifs <;> omega

end ProbeLimits.Pilot.Packed
