module

public import KVReads.RefineKV.CenteredLogits
import Mathlib.Tactic

/-! An exact centroid page, its mass gain, and its conditional value error. -/

@[expose] public section

namespace KVReads.RefineKV

open scoped BigOperators

/-- A nonempty page at one fixed query. All row scores use the head's common logit shift. -/
structure Page (V : Type*) [NormedAddCommGroup V] where
  rows : ℕ
  rows_pos : 0 < rows
  score : Fin rows → ℝ
  value : Fin rows → V
  delta : ℝ
  cap : ℝ
  deviation_le : ∀ i, |score i - realMean score| ≤ delta
  norm_value_le : ∀ i, ‖value i‖ ≤ cap

namespace Page

variable {V : Type*} [NormedAddCommGroup V]
variable (p : Page V)

noncomputable def centroidMass : ℝ := p.rows * Real.exp (realMean p.score)

noncomputable def exactMass : ℝ := ∑ i, Real.exp (p.score i)

noncomputable def massMargin : ℝ := p.centroidMass * (Real.cosh p.delta - 1)

/-- The cached distortion is normalized by the global original-value norm cap. -/
noncomputable def distortion (Vmax : ℝ) : ℝ :=
  p.centroidMass * (p.cap / Vmax) * Real.tanh (p.delta / 2)

private theorem row_nonempty : Nonempty (Fin p.rows) := ⟨⟨0, p.rows_pos⟩⟩

theorem centroidMass_pos : 0 < p.centroidMass := by
  have hn : 0 < (p.rows : ℝ) := by exact_mod_cast p.rows_pos
  exact mul_pos hn (Real.exp_pos _)

theorem exactMass_pos : 0 < p.exactMass := by
  let := p.row_nonempty
  exact Finset.sum_pos (fun i _ ↦ Real.exp_pos (p.score i)) Finset.univ_nonempty

theorem cap_nonneg : 0 ≤ p.cap :=
  (norm_nonneg _).trans (p.norm_value_le ⟨0, p.rows_pos⟩)

theorem delta_nonneg : 0 ≤ p.delta :=
  (abs_nonneg _).trans (p.deviation_le ⟨0, p.rows_pos⟩)

theorem distortion_nonneg {Vmax : ℝ} (hmax : 0 ≤ Vmax) : 0 ≤ p.distortion Vmax := by
  have ht : 0 ≤ Real.tanh (p.delta / 2) := by
    rw [Real.tanh_eq]
    apply div_nonneg _ (by positivity)
    exact sub_nonneg.mpr (Real.exp_le_exp.mpr (by linarith [p.delta_nonneg]))
  exact mul_nonneg (mul_nonneg p.centroidMass_pos.le (div_nonneg p.cap_nonneg hmax)) ht

private theorem centered_sum :
    (∑ i, Real.exp (p.score i - realMean p.score)) = p.exactMass / Real.exp (realMean p.score) := by
  simp only [Real.exp_sub, exactMass, Finset.sum_div]

/-- At an exact centroid the mass can only increase on opening, by at most the cached margin. -/
theorem gain_bounds :
    0 ≤ p.exactMass - p.centroidMass ∧ p.exactMass - p.centroidMass ≤ p.massMargin := by
  let := p.row_nonempty
  have hcenter : realMean (fun i ↦ p.score i - realMean p.score) = 0 := by
    rw [realMean_sub, realMean_const, sub_self]
  have hb := centered_exp_bounds _ p.delta hcenter p.deviation_le
  have hm : p.centroidMass * realMean (fun i ↦ Real.exp (p.score i - realMean p.score)) =
      p.exactMass := by
    have hn : (p.rows : ℝ) ≠ 0 := by exact_mod_cast p.rows_pos.ne'
    rw [realMean, p.centered_sum, Fintype.card_fin, centroidMass]
    field_simp
  have hlow := mul_le_mul_of_nonneg_left hb.1 p.centroidMass_pos.le
  have hhigh := mul_le_mul_of_nonneg_left hb.2 p.centroidMass_pos.le
  rw [hm, mul_one] at hlow
  rw [hm] at hhigh
  exact ⟨sub_nonneg.mpr hlow, by dsimp [massMargin]; linarith⟩

theorem massMargin_nonneg : 0 ≤ p.massMargin := p.gain_bounds.1.trans p.gain_bounds.2

noncomputable def rowWeight (i : Fin p.rows) : ℝ := Real.exp (p.score i) / p.exactMass

theorem rowWeight_pos (i : Fin p.rows) : 0 < p.rowWeight i :=
  div_pos (Real.exp_pos _) p.exactMass_pos

theorem rowWeight_sum : ∑ i, p.rowWeight i = 1 := by
  simp only [rowWeight, ← Finset.sum_div]
  exact div_self p.exactMass_pos.ne'

private theorem rowWeight_centered (i : Fin p.rows) :
    p.rowWeight i = Real.exp (p.score i - realMean p.score) /
      (∑ j, Real.exp (p.score j - realMean p.score)) := by
  rw [p.centered_sum, Real.exp_sub, rowWeight]
  field_simp

theorem rowWeight_l1 :
    ∑ i, |p.rowWeight i - (p.rows : ℝ)⁻¹| ≤ 2 * Real.tanh (p.delta / 2) := by
  let := p.row_nonempty
  simpa only [p.rowWeight_centered, Fintype.card_fin] using
    softmax_uniform_l1 (fun i ↦ p.score i - realMean p.score) p.delta p.deviation_le

variable [NormedSpace ℝ V]

noncomputable def exactValue : V := ∑ i, p.rowWeight i • p.value i

noncomputable def meanValue : V := ∑ i, (p.rows : ℝ)⁻¹ • p.value i

/-- Grouping dense attention by pages preserves the original row-level numerator. -/
theorem exactMass_smul_exactValue :
    p.exactMass • p.exactValue = ∑ i, Real.exp (p.score i) • p.value i := by
  rw [exactValue, Finset.smul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [smul_smul, rowWeight, mul_div_cancel₀ _ p.exactMass_pos.ne']

theorem norm_exactValue_le : ‖p.exactValue‖ ≤ p.cap := by
  calc
    ‖p.exactValue‖ ≤ ∑ i, ‖p.rowWeight i • p.value i‖ := norm_sum_le _ _
    _ ≤ ∑ i, p.rowWeight i * p.cap := Finset.sum_le_sum fun i _ ↦ by
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos (p.rowWeight_pos i)]
      exact mul_le_mul_of_nonneg_left (p.norm_value_le i) (p.rowWeight_pos i).le
    _ = p.cap := by rw [← Finset.sum_mul, p.rowWeight_sum, one_mul]

/-- The difference between exact conditional attention and the uniform page value. -/
theorem norm_exactValue_sub_meanValue :
    ‖p.exactValue - p.meanValue‖ ≤ 2 * p.cap * Real.tanh (p.delta / 2) := by
  calc
    ‖p.exactValue - p.meanValue‖ =
        ‖∑ i, (p.rowWeight i - (p.rows : ℝ)⁻¹) • p.value i‖ := by
          simp only [exactValue, meanValue, sub_smul, Finset.sum_sub_distrib]
    _ ≤ ∑ i, ‖(p.rowWeight i - (p.rows : ℝ)⁻¹) • p.value i‖ := norm_sum_le _ _
    _ ≤ ∑ i, |p.rowWeight i - (p.rows : ℝ)⁻¹| * p.cap := Finset.sum_le_sum fun i _ ↦ by
      rw [norm_smul, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left (p.norm_value_le i) (abs_nonneg _)
    _ = (∑ i, |p.rowWeight i - (p.rows : ℝ)⁻¹|) * p.cap := (Finset.sum_mul ..).symm
    _ ≤ (2 * Real.tanh (p.delta / 2)) * p.cap := mul_le_mul_of_nonneg_right p.rowWeight_l1 p.cap_nonneg
    _ = _ := by ring

end Page

end KVReads.RefineKV
