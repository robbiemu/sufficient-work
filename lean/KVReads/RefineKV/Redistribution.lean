module

public import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Tactic

/-! Estimates for changing a positive normalizer and for weighted value errors. -/

@[expose] public section

namespace KVReads.RefineKV

open scoped BigOperators

variable {ι V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem norm_weighted_sum_le (s : Finset ι) (w cap : ι → ℝ) (v : ι → V)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ i ∈ s, ‖v i‖ ≤ cap i) :
    ‖∑ i ∈ s, w i • v i‖ ≤ ∑ i ∈ s, w i * cap i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro i hi
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw i hi)]
  exact mul_le_mul_of_nonneg_left (hv i hi) (hw i hi)

theorem norm_weighted_sum_le_const (s : Finset ι) (w : ι → ℝ) (v : ι → V) (cap : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ i ∈ s, ‖v i‖ ≤ cap) :
    ‖∑ i ∈ s, w i • v i‖ ≤ (∑ i ∈ s, w i) * cap := by
  rw [Finset.sum_mul]
  exact norm_weighted_sum_le s w (fun _ ↦ cap) v hw hv

/-- Add a nonnegative correction mass and its value numerator to a positive mixture. -/
theorem norm_redistribution_le {Z G B : ℝ} (hZ : 0 < Z) (hG : 0 ≤ G)
    (base correction : V) (hbase : ‖base‖ ≤ Z * B) (hcorr : ‖correction‖ ≤ G * B) :
    ‖(Z + G)⁻¹ • (base + correction) - Z⁻¹ • base‖ ≤ 2 * B * (G / (Z + G)) := by
  have htotal : 0 < Z + G := by linarith
  have hmean : ‖Z⁻¹ • base‖ ≤ B := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hZ), ← div_eq_inv_mul]
    exact (div_le_iff₀ hZ).2 (by simpa [mul_comm] using hbase)
  let diff := (Z + G)⁻¹ • (base + correction) - Z⁻¹ • base
  have hid : (Z + G) • diff = correction - G • (Z⁻¹ • base) := by
    dsimp only [diff]
    rw [smul_sub, smul_inv_smul₀ htotal.ne', add_smul, smul_inv_smul₀ hZ.ne']
    abel
  have hscaled : ‖diff‖ * (Z + G) ≤ 2 * B * G := calc
    ‖diff‖ * (Z + G) = ‖(Z + G) • diff‖ := by
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos htotal, mul_comm]
    _ = ‖correction - G • (Z⁻¹ • base)‖ := congrArg norm hid
    _ ≤ ‖correction‖ + ‖G • (Z⁻¹ • base)‖ := norm_sub_le _ _
    _ ≤ G * B + G * B := by
      rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hG]
      exact add_le_add hcorr (mul_le_mul_of_nonneg_left hmean hG)
    _ = _ := by ring
  rw [← mul_div_assoc]
  exact (le_div_iff₀ htotal).2 hscaled

end KVReads.RefineKV
