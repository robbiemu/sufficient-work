module

public import WalshSigns.Scan.Rough.Maps
public import Mathlib.Data.List.FinRange
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Complete cycles give an a priori variance budget for the whole schedule.
Only this proof consults the pairwise collision counts. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (energy)

def cycles (q : ℕ) : ℕ → List (Fin q)
  | 0 => []
  | n + 1 => List.finRange q ++ cycles q n

def schedule (L q : ℕ) := cycles q (12 * L * q)

theorem cycles_length (q n : ℕ) : (cycles q n).length = n * q := by
  induction n with
  | zero => simp [cycles]
  | succ n ih => simp only [cycles, List.length_append, List.length_finRange, ih]; ring

theorem schedule_length (L q : ℕ) : (schedule L q).length = 12 * L * q ^ 2 := by
  rw [schedule, cycles_length]
  ring

variable {q : ℕ}

theorem cycles_sum (n : ℕ) (f : Fin q → ℝ) :
    ((cycles q n).map f).sum = n * ∑ t, f t := by
  induction n with
  | zero => simp [cycles]
  | succ n ih =>
    rw [cycles, List.map_append, List.sum_append, ih,
      ← List.sum_toFinset _ (List.nodup_finRange q), List.toFinset_finRange, Nat.cast_succ]
    ring

variable {ι : Type} [Fintype ι] {h : Maps q ι} {η : ℝ}

def allowance (h : Maps q ι) (x : ι → ℝ) (ts : List (Fin q)) : ℝ :=
  (ts.map fun t => mass (h t) x).sum / (q : ℝ) ^ 2

theorem allowance_cons (x : ι → ℝ) (t : Fin q) (ts : List (Fin q)) :
    allowance h x (t :: ts) = mass (h t) x / (q : ℝ) ^ 2 + allowance h x ts := by
  simp only [allowance, List.map_cons, List.sum_cons, add_div]

theorem allowance_le (L : ℕ) (hq : 0 < q) (hh : Scattered η h) (hη : 0 ≤ η)
    {x : ι → ℝ} (hx : (∑ i, |x i|) ≤ 2 ∧ energy x ≤ 8 * η) :
    allowance h x (schedule L q) ≤ 144 * L * η := by
  rw [allowance, schedule, cycles_sum]
  refine (div_le_div_of_nonneg_right
    (mul_le_mul_of_nonneg_left (mass_cycle_le hh hη hx) (Nat.cast_nonneg _))
    (sq_nonneg (q : ℝ))).trans_eq ?_
  push_cast
  field_simp
  ring

end WalshSigns.Scan.Rough
