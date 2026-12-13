module

public import KVReads.Li.Accuracy.Emitter
import Mathlib.Tactic.Ring

/-!
# Original energy and centering

The target mean and RMS always use every original row. No extra reference row
is assumed, and the addressed window may be empty.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.SharedMarks.ChargedWords
open scoped InnerProductSpace

abbrev Output := EuclideanSpace ℝ (Fin 128)

variable {ι : Type*} [Fintype ι] [Nonempty ι] {w : ι → ℝ}

/-- The numerator formed with coefficients `x`, centered at the original mean. -/
noncomputable def residual (w : ι → ℝ) (v : ι → Output) (x : ι → ℝ) : Output :=
  (∑ i, x i • v i) - (∑ i, x i) • mean w v

/-- The two deterministic inequalities in (5), for the exact HT coefficients. -/
def Good (w : ι → ℝ) (v : ι → Output) (x : ι → ℝ) : Prop :=
  3 * (∑ i, w i) / 4 ≤ ∑ i, x i ∧
  ‖residual w v x‖ ≤ (∑ i, w i) * rms w v / 80

theorem residual_eq (hw : ∀ i, 0 < w i) (v : ι → Output) (x : ι → ℝ) :
    residual w v x = ∑ i, (x i - w i) • (v i - mean w v) := by
  simp only [residual, sub_smul, smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul,
    total_smul_mean (total_pos hw).ne', sub_sub_sub_cancel_right]

theorem energy_eq (hw : ∀ i, 0 < w i) (v : ι → Output) :
    ∑ i, w i * ‖v i‖^2 = (∑ i, w i) * rms w v ^ 2 := by
  have hD := total_pos hw
  have hE := Finset.sum_nonneg (s := Finset.univ) fun i _ =>
    mul_nonneg (hw i).le (sq_nonneg ‖v i‖)
  rw [rms_eq_ratio, Real.sq_sqrt (div_nonneg hE hD.le), mul_div_cancel₀ _ hD.ne']

/-- Subtracting the original mean removes exactly its squared norm times the mass. -/
theorem centeredEnergy (hw : ∀ i, 0 < w i) (v : ι → Output) :
    ∑ i, w i * ‖v i - mean w v‖^2 =
      (∑ i, w i) * rms w v ^ 2 - (∑ i, w i) * ‖mean w v‖^2 := by
  let o := mean w v
  have hi : ∑ i, w i * ⟪v i, o⟫_ℝ = (∑ i, w i) * ‖o‖^2 := by
    have h := congrArg (fun y => ⟪y, o⟫_ℝ) (total_smul_mean (total_pos hw).ne' v).symm
    simpa only [o, sum_inner, real_inner_smul_left, real_inner_self_eq_norm_sq] using h
  have hrow (i : ι) : w i * ‖v i - o‖^2 =
      w i * ‖v i‖^2 - 2 * (w i * ⟪v i, o⟫_ℝ) + w i * ‖o‖^2 := by
    rw [norm_sub_sq_real]
    ring
  change ∑ i, w i * ‖v i - o‖^2 = _ - (∑ i, w i) * ‖o‖^2
  simp_rw [hrow]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul,
    hi, energy_eq hw]
  ring

theorem mean_norm_le (hw : ∀ i, 0 < w i) (v : ι → Output) :
    ‖mean w v‖ ≤ rms w v := by
  have h := Finset.sum_nonneg (s := Finset.univ) fun i _ =>
    mul_nonneg (hw i).le (sq_nonneg ‖v i - mean w v‖)
  rw [centeredEnergy hw, sub_nonneg] at h
  exact (sq_le_sq₀ (norm_nonneg _) (rms_nonneg _ _)).mp
    (le_of_mul_le_mul_left h (total_pos hw))

/-- A zero weighted RMS, with positive weights, forces every vector to vanish. -/
theorem values_zero (hw : ∀ i, 0 < w i) (v : ι → Output) (hM : rms w v = 0) :
    ∀ i, v i = 0 := by
  have hE := energy_eq hw v
  rw [hM, zero_pow (by decide : 2 ≠ 0), mul_zero] at hE
  have hrow := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => mul_nonneg (hw i).le (sq_nonneg ‖v i‖))).mp hE
  intro i
  have hi := (mul_eq_zero.mp (hrow i (Finset.mem_univ _))).resolve_left (hw i).ne'
  exact norm_eq_zero.mp ((pow_eq_zero_iff (by decide : 2 ≠ 0)).mp hi)

end KVReads.Li.Accuracy
