module

public import WalshSigns.Scan.Problem
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Normalization and the final peak

Normalize once per input and keep the zero vector fixed. The strict
margin of the walk may become equality after restoring a zero norm.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Bank Table)
open Parameters (lam lam_pos)
open CappedEnergy (energy)

variable {m d : ℕ} {x : Bank m d} {A : Table d} {s : Fin d → ℝ}

def unitRow (v : Fin d → ℝ) : Fin d → ℝ :=
  let a := length v
  if a = 0 then 0 else fun j => v j / a

def unitBank (x : Bank m d) : Bank m d := fun i => unitRow (x i)

theorem length_sq (v : Fin d → ℝ) : length v ^ 2 = energy v :=
  Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)

theorem unitRow_energy (v : Fin d → ℝ) : energy (unitRow v) ≤ 1 := by
  by_cases h : length v = 0
  · simp [unitRow, h, energy]
  simp only [unitRow, ite_eq_right h, energy, div_pow]
  simp only [div_eq_mul_inv, ← Finset.sum_mul]
  rw [← div_eq_mul_inv]
  change energy v / length v ^ 2 ≤ 1
  rw [← length_sq, div_self (pow_ne_zero 2 h)]

theorem restore (v : Fin d → ℝ) (j : Fin d) : length v * unitRow v j = v j := by
  by_cases h : length v = 0
  · have hv : v j ^ 2 ≤ energy v :=
      Finset.single_le_sum (f := fun i => v i ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j)
    rw [← length_sq, h, zero_pow (by decide)] at hv
    rw [h, zero_mul, eq_comm, ← sq_eq_zero_iff, le_antisymm hv (sq_nonneg _)]
  simp only [unitRow, ite_eq_right h, mul_div_cancel₀ _ h]

theorem unitBank_energy (x : Bank m d) (i : Fin m) : energy (unitBank x i) ≤ 1 :=
  unitRow_energy _

theorem transform_eq (A : Table d) (v s : Fin d → ℝ) (k : Fin d) :
    transform A v s k =
      (length v / Real.sqrt d) * (∑ j, A k j * unitRow v j * s j) := by
  rw [transform, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  conv_lhs => rw [← restore v j]
  ring

theorem restore_bound (hs : ∀ j, CappedEnergy.IsSign (s j))
    (h : ∀ i k, |∑ j, A k j * unitBank x i j * s j| ≤ lam m d) :
    Meets A x s := by
  refine ⟨hs, fun i k => ?_⟩
  have hn : 0 ≤ length (x i) / Real.sqrt d :=
    div_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  rw [transform_eq, abs_mul, abs_of_nonneg hn, threshold,
    Real.sqrt_div' _ (Nat.cast_nonneg _)]
  exact (mul_le_mul_of_nonneg_left (h i k) hn).trans_eq (by unfold lam; ring)

theorem Margin.meets (hm : 0 < m) (hd : 0 < d) (h : Margin A (unitBank x) s) :
    Meets A x s := by
  refine restore_bound h.1 (fun i k => (h.2 i k).le.trans ?_)
  exact sub_le_self _ (div_nonneg (Real.log_nonneg (by norm_num)) (lam_pos hm hd).le)

end WalshSigns.Scan
