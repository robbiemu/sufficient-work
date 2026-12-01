module

public import KVReads.RefineKV.Certificate
import Mathlib.Tactic

/-! Exact centroid pages and the unit suffix for the certificate examples. -/

@[expose] public section

namespace KVReads.RefineKV.Example

open scoped BigOperators

/-- A nonempty page with zero logits and the same scalar value on every row. -/
noncomputable def flat (n : ℕ) (hn : 0 < n) (v : ℝ) : Page ℝ where
  rows := n
  rows_pos := hn
  score := fun _ ↦ 0
  value := fun _ ↦ v
  delta := 0
  cap := |v|
  deviation_le := fun _ ↦ by simp [realMean]
  norm_value_le := fun _ ↦ le_rfl

/-- The first half has score minus log 2 and the second half has score plus log 2. -/
noncomputable def symmetricScore (k : ℕ) : Fin (k + k) → ℝ :=
  Fin.addCases (fun _ ↦ -Real.log 2) (fun _ ↦ Real.log 2)

theorem symmetricScore_mean (k : ℕ) : realMean (symmetricScore k) = 0 := by
  rw [realMean, Fin.sum_univ_add]
  simp only [symmetricScore, Fin.addCases_left, Fin.addCases_right]
  simp [nsmul_eq_mul]

noncomputable def symmetric (k : ℕ) (hk : 0 < k) (v : ℝ) : Page ℝ where
  rows := k + k
  rows_pos := by omega
  score := symmetricScore k
  value := fun _ ↦ v
  delta := Real.log 2
  cap := |v|
  deviation_le := fun i ↦ by
    rw [symmetricScore_mean, sub_zero]
    refine Fin.addCases (fun j ↦ ?_) (fun j ↦ ?_) i
    · simp only [symmetricScore, Fin.addCases_left, abs_neg]
      exact (abs_of_nonneg (Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2))).le
    · simp only [symmetricScore, Fin.addCases_right]
      exact (abs_of_nonneg (Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2))).le
  norm_value_le := fun _ ↦ le_rfl

theorem cosh_log_two : Real.cosh (Real.log 2) = 5 / 4 := by
  norm_num [Real.cosh_eq, Real.exp_neg, Real.exp_log (by norm_num : (0 : ℝ) < 2)]

theorem tanh_log_two_half : Real.tanh (Real.log 2 / 2) = 1 / 3 := by
  have h : Real.exp (Real.log 2 / 2) * Real.exp (Real.log 2 / 2) = 2 := by
    rw [← Real.exp_add, show Real.log 2 / 2 + Real.log 2 / 2 = Real.log 2 by ring,
      Real.exp_log (by norm_num)]
  rw [Real.tanh_eq, Real.exp_neg]
  field_simp
  nlinarith only [h]

theorem flat_coefficients (n : ℕ) (hn : 0 < n) (v : ℝ) :
    (flat n hn v).centroidMass = n ∧ (flat n hn v).exactMass = n ∧
      (flat n hn v).massMargin = 0 ∧ (flat n hn v).distortion 1 = 0 := by
  simp [flat, Page.centroidMass, Page.exactMass, Page.massMargin, Page.distortion, realMean]
  exact Finset.card_fin _

/-- One exact zero-logit row of value one supplies the suffix mass and the global norm cap. -/
noncomputable def suffix : Page ℝ := flat 1 (by decide) 1

theorem suffix_mass_value : suffix.exactMass = 1 ∧ suffix.exactValue = 1 := by
  constructor
  · simpa only [suffix, Nat.cast_one] using (flat_coefficients 1 (by decide) 1).2.1
  · change (∑ i, suffix.rowWeight i * 1) = 1
    simpa only [mul_one] using suffix.rowWeight_sum

theorem symmetric_coefficients (k : ℕ) (hk : 0 < k) (v : ℝ) :
    (symmetric k hk v).centroidMass = 2 * k ∧ (symmetric k hk v).exactMass = 5 * k / 2 ∧
      (symmetric k hk v).massMargin = k / 2 ∧ (symmetric k hk v).distortion 1 = 2 * k * |v| / 3 := by
  have ha : (symmetric k hk v).centroidMass = 2 * k := by
    change ((k + k : ℕ) : ℝ) * Real.exp (realMean (symmetricScore k)) = _
    rw [symmetricScore_mean, Real.exp_zero, mul_one, Nat.cast_add, two_mul]
  have hz : (symmetric k hk v).exactMass = 5 * k / 2 := by
    change (∑ i, Real.exp (symmetricScore k i)) = _
    rw [Fin.sum_univ_add]
    simp only [symmetricScore, Fin.addCases_left, Fin.addCases_right]
    norm_num [Real.exp_neg, Real.exp_log (by norm_num : (0 : ℝ) < 2), nsmul_eq_mul]
    ring
  refine ⟨ha, hz, ?_, ?_⟩
  · rw [Page.massMargin, ha]
    change 2 * (k : ℝ) * (Real.cosh (Real.log 2) - 1) = _
    rw [cosh_log_two]
    ring
  · rw [Page.distortion, ha]
    change 2 * (k : ℝ) * (|v| / 1) * Real.tanh (Real.log 2 / 2) = _
    rw [tanh_log_two_half]
    ring

private theorem constant_page_values {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    (p : Page V) (v : V) (h : ∀ i, p.value i = v) : p.exactValue = v ∧ p.meanValue = v := by
  constructor
  · simp only [Page.exactValue, h, ← Finset.sum_smul, p.rowWeight_sum, one_smul]
  · have hn : (p.rows : ℝ) ≠ 0 := by exact_mod_cast p.rows_pos.ne'
    simp only [Page.meanValue, h, ← Finset.sum_smul]
    simp [nsmul_eq_mul, hn]

/-- With constant values, every opening set produces exactly that value for both readers. -/
theorem constant_outputs {ι V : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup V] [NormedSpace ℝ V] (pages : ι → Page V) (opened : Finset ι)
    (v : V) {suffixMass : ℝ} (hs : 0 < suffixMass) (hv : ∀ c i, (pages c).value i = v) :
    denseOutput pages suffixMass v = v ∧ mixedOutput pages opened suffixMass v = v := by
  have he (c : ι) := (constant_page_values (pages c) v (hv c)).1
  have hm (c : ι) := (constant_page_values (pages c) v (hv c)).2
  have hz : 0 < suffixMass + ∑ c, (pages c).exactMass :=
    add_pos_of_pos_of_nonneg hs (Finset.sum_nonneg fun c _ ↦ (pages c).exactMass_pos.le)
  constructor
  · simp only [denseOutput, he, ← Finset.sum_smul, ← add_smul]
    exact inv_smul_smul₀ hz.ne' v
  · simp only [mixedOutput, mixedNumerator, exactPrefixNumerator, he, hm,
      ← Finset.sum_smul, ← add_smul]
    exact inv_smul_smul₀ (mixedMass_pos_of_suffix_pos pages opened hs).ne' v

end KVReads.RefineKV.Example
