module

public import KVReads.Halfspace.Tree.Writer
public import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.Ring

/-!
# From uncertain mass to uncertain work

Hölder with the constant vector of ones bounds the sum of the child
potentials. Keeping the fanout as a power of two avoids constructing a
giant rational approximation to the contraction coefficient.
-/

@[expose] public noncomputable section

namespace KVReads.Halfspace

def alpha : ℝ := 1 - 1 / 500000

theorem alpha_pos : 0 < alpha := by norm_num [alpha]

theorem alpha_lt_one : alpha < 1 := by norm_num [alpha]

def contraction : ℝ := 2 ^ (463000 * (1 - alpha) - alpha)

theorem contraction_pos : 0 < contraction := Real.rpow_pos_of_pos (by norm_num) _

theorem contraction_lt_one : contraction < 1 :=
  Real.rpow_lt_one_of_one_lt_of_neg (by norm_num) (by norm_num [alpha])

def treeConstant : ℝ := (1 - contraction)⁻¹

theorem treeConstant_pos : 0 < treeConstant :=
  inv_pos.mpr (sub_pos.mpr contraction_lt_one)

theorem one_le_treeConstant : 1 ≤ treeConstant :=
  (one_le_inv₀ (sub_pos.mpr contraction_lt_one)).mpr (sub_le_self _ contraction_pos.le)

theorem one_le_potential {m : ℕ} (hm : 0 < m) : 1 ≤ (m : ℝ) ^ alpha :=
  Real.one_le_rpow (by exact_mod_cast hm) alpha_pos.le

namespace Tree

private theorem fanout_power :
    (fanout : ℝ) ^ (1 - alpha) = (2 : ℝ) ^ (463000 * (1 - alpha)) := by
  unfold fanout
  rw [Nat.cast_pow, ← Real.rpow_natCast_mul (by positivity)]
  norm_num

variable {ι : Type}

/-- Hölder at exponents `1/(1-α)` and `1/α`. The empty set is allowed. -/
theorem holder (s : Finset ι) (w : ι → ℕ) :
    ∑ i ∈ s, (w i : ℝ) ^ alpha ≤
      (s.card : ℝ) ^ (1 - alpha) * (∑ i ∈ s, (w i : ℝ)) ^ alpha := by
  have hp : (1 - alpha)⁻¹.HolderConjugate alpha⁻¹ := by
    exact ⟨by simp, inv_pos.mpr (sub_pos.mpr alpha_lt_one), inv_pos.mpr alpha_pos⟩
  have powers (i : ι) : ((w i : ℝ) ^ alpha) ^ alpha⁻¹ = w i :=
    Real.rpow_rpow_inv (by positivity) alpha_pos.ne'
  have hh := Real.inner_le_Lp_mul_Lq_of_nonneg s
    (f := fun _ => 1) (g := fun i => (w i : ℝ) ^ alpha) hp
    (fun _ _ => zero_le_one) (fun _ _ => by positivity)
  simpa only [one_mul, one_div, inv_inv, Real.one_rpow, Finset.sum_const,
    nsmul_eq_mul, mul_one, powers] using hh

/-- The mixed children use at most half the rows. The number of possible
children is capped before the query. These are the only two inputs here. -/
theorem contract {m : ℕ} (s : Finset ι) (w : ι → ℕ)
    (budget : 2 * ∑ i ∈ s, w i ≤ m) (bounded : s.card ≤ fanout) :
    ∑ i ∈ s, (w i : ℝ) ^ alpha ≤ contraction * (m : ℝ) ^ alpha := by
  have mass : ∑ i ∈ s, (w i : ℝ) ≤ (m : ℝ) / 2 := by
    rw [← Nat.cast_sum, le_div_iff₀ (by norm_num : (0 : ℝ) < 2), mul_comm]
    exact_mod_cast budget
  have hsum : 0 ≤ ∑ i ∈ s, (w i : ℝ) :=
    Finset.sum_nonneg fun _ _ => Nat.cast_nonneg _
  calc
    _ ≤ _ := holder s w
    _ ≤ (fanout : ℝ) ^ (1 - alpha) * ((m : ℝ) / 2) ^ alpha := by
      exact mul_le_mul
        (Real.rpow_le_rpow (by positivity) (Nat.cast_le.mpr bounded)
          (sub_nonneg.mpr alpha_lt_one.le))
        (Real.rpow_le_rpow hsum mass alpha_pos.le)
        (Real.rpow_nonneg hsum _) (by positivity)
    _ = _ := by
      rw [fanout_power, Real.div_rpow (by positivity) (by positivity), contraction,
        Real.rpow_sub (by positivity)]
      ring

/-- The unspent fraction of the potential pays for the current visit. -/
theorem pay_parent {m : ℕ} (hm : 0 < m) :
    1 + treeConstant * (contraction * (m : ℝ) ^ alpha) ≤
      treeConstant * (m : ℝ) ^ alpha := by
  have step : treeConstant * (1 - contraction) = 1 :=
    inv_mul_cancel₀ (sub_pos.mpr contraction_lt_one).ne'
  calc
    _ ≤ (m : ℝ) ^ alpha + treeConstant * (contraction * (m : ℝ) ^ alpha) :=
      add_le_add_left (one_le_potential hm) _
    _ = treeConstant * (1 - contraction) * (m : ℝ) ^ alpha +
        treeConstant * (contraction * (m : ℝ) ^ alpha) := by rw [step, one_mul]
    _ = _ := by ring

theorem pay_children {m : ℕ} (hm : 0 < m) (s : Finset ι) (w visits : ι → ℕ)
    (budget : 2 * ∑ i ∈ s, w i ≤ m) (bounded : s.card ≤ fanout)
    (below : ∀ i, (visits i : ℝ) ≤ treeConstant * (w i : ℝ) ^ alpha) :
    ((1 + ∑ i ∈ s, visits i : ℕ) : ℝ) ≤ treeConstant * (m : ℝ) ^ alpha := by
  rw [Nat.cast_add, Nat.cast_one, Nat.cast_sum]
  apply le_trans _ (pay_parent hm)
  refine add_le_add_right ?_ _
  calc
    _ ≤ ∑ i ∈ s, treeConstant * (w i : ℝ) ^ alpha :=
      Finset.sum_le_sum fun i _ => below i
    _ = treeConstant * ∑ i ∈ s, (w i : ℝ) ^ alpha := (Finset.mul_sum ..).symm
    _ ≤ _ := mul_le_mul_of_nonneg_left (contract s w budget bounded) treeConstant_pos.le

end Tree

end KVReads.Halfspace
