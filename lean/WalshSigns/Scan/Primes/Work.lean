module

public import WalshSigns.Scan.Primes.Sieve
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! Group the strides by binary length. Each new dyadic interval adds
at most B writes, since its 2^h strides each advance by at least 2^h. -/

@[expose] public section

namespace WalshSigns.Scan.Primes

open Finset

theorem visit_length (B i f x : ℕ) :
    (visit B i f x).length * i + x ≤ max x (B + i) := by
  induction f generalizing x with
  | zero => simp [visit]
  | succ f ih =>
    rw [visit]
    split
    next h =>
      have ht := ih (x + i)
      rw [max_eq_right (by omega)] at ht
      rw [List.length_cons, Nat.add_mul, one_mul]
      omega
    next => simp

def writes (B j : ℕ) := (marks B (j+2)).length

theorem writes_bound (B j : ℕ) : writes B j * (j+2) ≤ B := by
  have h := visit_length B (j+2) (B+1) ((j+2)*2)
  unfold writes marks
  omega

private theorem interval (B r : ℕ) (hr : 0 < r) :
    ∑ i ∈ range r, writes B (r+i) ≤ B := by
  apply Nat.le_of_mul_le_mul_right _ hr
  rw [sum_mul]
  calc
    _ ≤ ∑ _ ∈ range r, B := Finset.sum_le_sum fun i _ =>
      le_trans (Nat.mul_le_mul_left _ (by omega : r ≤ r + i + 2)) (writes_bound B (r+i))
    _ = B * r := by simp [mul_comm]

theorem prefixes (B h : ℕ) :
    ∑ j ∈ range (2^h), writes B j ≤ (h+1) * B := by
  induction h with
  | zero =>
    simp only [pow_zero, sum_range_one, zero_add, one_mul]
    have := writes_bound B 0
    omega
  | succ h ih =>
    rw [pow_succ, mul_two, sum_range_add, Nat.succ_mul]
    exact Nat.add_le_add ih (interval _ _ (Nat.two_pow_pos _))

/-- Per stride allow a loop test, setup, terminal tests and increments.
The linear term also pays for clearing the bit array, scanning its entries,
writing the surviving primes in order and reading the requested prefix.
Each visit includes a comparison, index addition, mark and loop overhead. -/
def work (B : ℕ) : ℕ := 40 * (B+1) + 12 * ∑ j ∈ range B, writes B j

theorem work_bound {B h : ℕ} (hb : B ≤ 2^h) :
    work B ≤ 40 * (B+1) + 12 * ((h+1) * B) := by
  apply Nat.add_le_add_left
  exact Nat.mul_le_mul_left _ ((sum_le_sum_of_subset (range_mono hb)).trans (prefixes B h))

theorem work_le_square (B : ℕ) : work B ≤ 52 * (B+1)^2 := by
  refine (work_bound (Nat.lt_two_pow_self (n := B)).le).trans ?_
  rw [show 52 * (B+1)^2 = 40 * (B+1) + 12 * ((B+1) * B) + (B+1) * (40*B+12) by ring]
  exact Nat.le_add_right ..

end WalshSigns.Scan.Primes
