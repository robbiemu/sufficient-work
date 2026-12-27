module

public import Mathlib.Data.Nat.Basic

/-! Parallel arithmetic for the uniform pilot. Each 72-bit digit stores one
entry. The low 71 bits suffice even for 61 times the total number of subsets
of 64 vertices. The last bit will compare the two branches of the recurrence. -/

@[expose] public section

namespace ProbeLimits.Pilot.Packed

def base : ℕ := 2^72
def guard : ℕ := 2^71

theorem positive : 0 < base := by decide

def cell (x i : ℕ) := x / base^i % base

@[simp] theorem zero_cell (i : ℕ) : cell 0 i = 0 := by simp [cell]

theorem cell_small {x : ℕ} (hx : x < base) (i : ℕ) :
    cell x i = if i = 0 then x else 0 := by
  cases i with
  | zero => simp [cell, Nat.mod_eq_of_lt hx]
  | succ i =>
    have h : x < base^(i+1) :=
      Nat.lt_of_lt_of_le hx (by
        simpa only [Nat.pow_one] using Nat.pow_le_pow_right positive (show 1 ≤ i+1 by omega))
    simp [cell,Nat.div_eq_of_lt h]

theorem cell_add {x y : ℕ} (h : ∀ i, cell x i + cell y i < base) (i : ℕ) :
    cell (x+y) i = cell x i + cell y i := by
  unfold cell at h
  have div (k : ℕ) : (x+y) / base^k = x/base^k + y/base^k := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Nat.pow_succ, ← Nat.div_div_eq_div_mul, ih, Nat.add_div positive,
          ite_eq_right (Nat.not_le_of_lt (h k)), Nat.add_zero, Nat.div_div_eq_div_mul,
          Nat.div_div_eq_div_mul]
  unfold cell
  rw [div,Nat.add_mod,Nat.mod_eq_of_lt (h i)]

private theorem mul_split (x a : ℕ) (h : x % base * a < base) :
    x*a / base = x / base * a ∧ x*a % base = x % base * a := by
  have e : x*a = base*(x/base*a) + x%base*a := by
    rw [← Nat.mul_assoc, ← Nat.add_mul,Nat.div_add_mod]
  rw [e, Nat.mul_add_div positive, Nat.div_eq_of_lt h, Nat.add_zero, Nat.mul_add_mod,
      Nat.mod_eq_of_lt h]
  exact ⟨rfl,rfl⟩

theorem cell_mul {x a : ℕ} (h : ∀ i, cell x i * a < base) (i : ℕ) :
    cell (x*a) i = cell x i * a := by
  have div (k : ℕ) : x*a / base^k = x/base^k * a := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Nat.pow_succ, ← Nat.div_div_eq_div_mul, ih, (mul_split _ _ (h k)).1,
          Nat.div_div_eq_div_mul]
  unfold cell
  rw [div, (mul_split _ _ (h i)).2]

private theorem ordered {x y : ℕ} (h : ∀ i, cell y i ≤ cell x i) : y ≤ x := by
  have pre (k : ℕ) : y % base^k ≤ x % base^k := by
    induction k with
    | zero => simp [Nat.mod_one]
    | succ k ih =>
      rw [Nat.mod_pow_succ,Nat.mod_pow_succ (x := x)]
      exact Nat.add_le_add ih (Nat.mul_le_mul_left _ (h k))
  have hi : y < base^y := Nat.lt_pow_self (by decide)
  have hi' := Nat.le_trans (pre y) (Nat.mod_le ..)
  rwa [Nat.mod_eq_of_lt hi] at hi'

private theorem sub_split (x y : ℕ) (h₁ : y ≤ x) (h₂ : y % base ≤ x % base) :
    (x-y) / base = x / base - y / base ∧ (x-y) % base = x % base - y % base := by
  have lt := Nat.mod_lt x positive
  have small : x%base - y%base < base := by omega
  have e : x-y = base*(x/base-y/base) + (x%base - y%base) := by
    rw [Nat.mul_sub]
    have a := Nat.div_add_mod x base
    have b := Nat.div_add_mod y base
    have c := Nat.mul_le_mul_left base (Nat.div_le_div_right (c := base) h₁)
    omega
  rw [e, Nat.mul_add_div positive, Nat.div_eq_of_lt small, Nat.add_zero, Nat.mul_add_mod,
      Nat.mod_eq_of_lt small]
  exact ⟨rfl,rfl⟩

theorem cell_sub {x y : ℕ} (h : ∀ i, cell y i ≤ cell x i) (i : ℕ) :
    cell (x-y) i = cell x i - cell y i := by
  have div (k : ℕ) : (x-y) / base^k = x/base^k - y/base^k := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Nat.pow_succ, ← Nat.div_div_eq_div_mul, ih,
          (sub_split _ _ (Nat.div_le_div_right (ordered h)) (h k)).1,
          Nat.div_div_eq_div_mul,Nat.div_div_eq_div_mul]
  unfold cell
  rw [div,(sub_split _ _ (Nat.div_le_div_right (ordered h)) (h i)).2]

theorem cell_and (x y i : ℕ) : cell (x &&& y) i = cell x i &&& cell y i := by
  simp only [cell,base,← Nat.pow_mul,Nat.and_div_two_pow,Nat.and_mod_two_pow]

end ProbeLimits.Pilot.Packed
