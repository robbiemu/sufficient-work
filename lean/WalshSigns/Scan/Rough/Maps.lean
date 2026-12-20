module

public import WalshSigns.Research.Level
public import Mathlib.Data.Fintype.Fin
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! One complete cycle of maps. We count ordered collisions before considering which
columns are live, so this estimate works unchanged for adaptive sets of live columns. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (energy)

abbrev Maps (q : ℕ) (ι : Type) := Fin q → ι → Fin q

variable {ι : Type} {q : ℕ} {η : ℝ}

def Scattered (η : ℝ) (h : Maps q ι) : Prop :=
  ∀ i j, i ≠ j →
    ((Finset.univ.filter fun t => h t i = h t j).card : ℝ) ≤ q * η

variable [Fintype ι]

/-- All pairs in common bins for one map, including the diagonal. -/
def mass (g : ι → Fin q) (x : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, if g i = g j then |x i| * |x j| else 0

omit [Fintype ι] in
private theorem count_pair [DecidableEq ι] {h : Maps q ι} (hh : Scattered η h)
    (hη : 0 ≤ η) (x : ι → ℝ) (i j : ι) :
    (∑ t, if h t i = h t j then |x i| * |x j| else 0) ≤
      (q : ℝ) * ((if i = j then x i ^ 2 else 0) + η * |x i| * |x j|) := by
  by_cases hij : i = j
  · subst j
    simp only [ite_true, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← sq, sq_abs]
    exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (by positivity)) (Nat.cast_nonneg _)
  · rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, ite_eq_right hij, zero_add]
    exact (mul_le_mul_of_nonneg_right (hh i j hij) (by positivity)).trans_eq (by ring)

theorem mass_cycle {h : Maps q ι} (hh : Scattered η h)
    (hη : 0 ≤ η) (x : ι → ℝ) :
    (∑ t, mass (h t) x) ≤ (q : ℝ) * (energy x + η * (∑ i, |x i|) ^ 2) := by
  classical
  unfold mass
  rw [Finset.sum_comm]
  calc
    _ ≤ ∑ i, ∑ j, (q : ℝ) * ((if i = j then x i ^ 2 else 0) + η * |x i| * |x j|) := by
      apply Finset.sum_le_sum
      intro i _
      rw [Finset.sum_comm]
      exact Finset.sum_le_sum fun j _ => count_pair hh hη x i j
    _ = _ := by
      simp only [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_ite_eq,
        Finset.mem_univ, ite_true, ← Finset.sum_mul, energy]
      ring

theorem mass_cycle_le {h : Maps q ι} (hh : Scattered η h) (hη : 0 ≤ η)
    {x : ι → ℝ} (hx : (∑ i, |x i|) ≤ 2 ∧ energy x ≤ 8 * η) :
    (∑ t, mass (h t) x) ≤ (q : ℝ) * (12 * η) := by
  refine (mass_cycle hh hη x).trans (mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _))
  have hsq := pow_le_pow_left₀ (Finset.sum_nonneg fun i _ => abs_nonneg (x i)) hx.1 2
  linarith only [hx.2, mul_le_mul_of_nonneg_left hsq hη]

end WalshSigns.Scan.Rough
