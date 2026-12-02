module

public import GradientSelection.Witness.Network.Coordinates
public import GradientSelection.Witness.Network.Panel
public import GradientSelection.Witness.Network.UniformBatch
import Mathlib.Tactic.Module
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Moments of the actual network gradients on a centered finite minibatch. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped BigOperators InnerProductSpace
open Real

variable {k b : ℕ}

def candidateGradient (s group : Bool) (i : Fin k) : ParameterSpace (Panel k) :=
  parameterVector (gradient panelKind s (groupRow group i))

def groupMean (k : ℕ) (s group : Bool) : ParameterSpace (Panel k) :=
  finiteAverage (candidateGradient (k := k) s group)

def poolMean (k : ℕ) (s : Bool) : ParameterSpace (Panel k) :=
  (1/2 : ℝ) • (groupMean k s true + groupMean k s false)

def meanDifference (k : ℕ) (s : Bool) : ParameterSpace (Panel k) :=
  (1/2 : ℝ) • (groupMean k s true - groupMean k s false)

def groupSign (group : Bool) : ℝ := if group then 1 else -1

theorem centered_groupMean (k : ℕ) (s group : Bool) :
    groupMean k s group - poolMean k s = groupSign group • meanDifference k s := by
  cases group <;> simp [poolMean, meanDifference, groupSign] <;> module

def centeredBatch (s group : Bool) (B : Batch k b) : ParameterSpace (Panel k) :=
  batchMean (candidateGradient s group) B - poolMean k s

theorem finiteAverage_centeredBatch (hb : 0 < b) (hbk : b ≤ k) (s group : Bool) :
    finiteAverage (centeredBatch (k := k) (b := b) s group) =
      groupSign group • meanDifference k s := by
  let _ := batch_nonempty hbk
  change finiteAverage (fun B : Batch k b ↦
    batchMean (candidateGradient s group) B - poolMean k s) = _
  rw [finiteAverage_sub, finiteAverage_const,
    finiteAverage_batchMean hb hbk, ← groupMean, centered_groupMean]

def groupKind (group : Bool) : RowKind := if group then .H else .D

/-- Squared norm of the private input-column component for a row in the group. -/
def groupVariance (group : Bool) : ℝ :=
  2 * (1/8 : ℝ)^2 * log 2 ^ 2 * wrongProbability (groupKind group) ^ 2

theorem groupVariance_bounds (group : Bool) : 0 ≤ groupVariance group ∧
    groupVariance group ≤ 1/4608 := by
  constructor
  · unfold groupVariance
    positivity
  · cases group <;> norm_num [groupVariance, groupKind, wrongProbability] <;>
      linarith only [logTwoSquared_bounds.2]

private def sharedGram (s group other : Bool) : ℝ :=
  let u := groupKind group
  let v := groupKind other
  2 * wrongProbability u * wrongProbability v *
    (featureValue u * featureValue v + 1 +
      log 2 ^ 2 * (center u * center v + offset s u * offset s v + 1/64))

private theorem candidateGradient_inner (s group other : Bool) (i j : Fin k) :
    ⟪candidateGradient s group i, candidateGradient s other j⟫_ℝ =
      sharedGram s group other + if group = other ∧ i = j then groupVariance group else 0 := by
  have hrows : groupRow group i = groupRow other j ↔ group = other ∧ i = j := by
    cases group <;> cases other
    · change (Sum.inl (Sum.inr i) : (Fin k ⊕ Fin k) ⊕ Bool) = .inl (.inr j) ↔ _
      simp
    · change (Sum.inl (Sum.inr i) : (Fin k ⊕ Fin k) ⊕ Bool) = .inl (.inl j) ↔ _
      simp
    · change (Sum.inl (Sum.inl i) : (Fin k ⊕ Fin k) ⊕ Bool) = .inl (.inr j) ↔ _
      simp
    · change (Sum.inl (Sum.inl i) : (Fin k ⊕ Fin k) ⊕ Bool) = .inl (.inl j) ↔ _
      simp
  rw [candidateGradient, candidateGradient, parameterVector_inner, gradient_gram]
  simp only [hrows, panelKind_groupRow]
  by_cases he : group = other ∧ i = j
  · rcases he with ⟨rfl, rfl⟩
    simp [sharedGram, groupVariance, groupKind]
    ring
  · simp [he, sharedGram, groupKind]

private def batchDeviation (s group : Bool) (B : Batch k b) : ParameterSpace (Panel k) :=
  batchMean (candidateGradient s group) B - groupMean k s group

private theorem batchDeviation_eq (s group : Bool) (B : Batch k b) :
    batchDeviation s group B = ∑ i, deviationWeight B i • candidateGradient s group i := by
  simp [batchDeviation, batchMean, groupMean, finiteAverage_eq_inv_smul_sum, deviationWeight, sub_smul,
    Finset.smul_sum, Finset.sum_sub_distrib]

private theorem inner_batchDeviation_gradient (hb : 0 < b) (hbk : b ≤ k)
    (s group other : Bool) (B : Batch k b) (j : Fin k) :
    ⟪batchDeviation s group B, candidateGradient s other j⟫_ℝ =
      if group = other then deviationWeight B j * groupVariance group else 0 := by
  rw [batchDeviation_eq, sum_inner]
  simp only [real_inner_smul_left, candidateGradient_inner, mul_add, Finset.sum_add_distrib,
    ← Finset.sum_mul, sum_deviationWeight B hb hbk, zero_mul, zero_add]
  by_cases h : group = other <;> simp [h, mul_ite]

private theorem inner_batchDeviation_groupMean (hb : 0 < b) (hbk : b ≤ k)
    (s group other : Bool) (B : Batch k b) :
    ⟪batchDeviation s group B, groupMean k s other⟫_ℝ = 0 := by
  rw [groupMean, finiteAverage_eq_inv_smul_sum, real_inner_smul_right, inner_sum]
  simp_rw [inner_batchDeviation_gradient hb hbk]
  by_cases h : group = other
  · simp [h, ← Finset.sum_mul, sum_deviationWeight B hb hbk]
  · simp [h]

private theorem batchDeviation_norm_sq (hb : 0 < b) (hbk : b ≤ k)
    (s group : Bool) (B : Batch k b) :
    ‖batchDeviation s group B‖^2 = groupVariance group * ((b : ℝ)⁻¹ - (k : ℝ)⁻¹) := by
  rw [← real_inner_self_eq_norm_sq]
  nth_rw 2 [batchDeviation_eq]
  rw [inner_sum, ← sum_deviationWeight_sq B hb hbk, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  simp only [real_inner_smul_right, inner_batchDeviation_gradient hb hbk, eq_self, ite_true]
  ring

theorem centeredBatch_norm_sq (hb : 0 < b) (hbk : b ≤ k)
    (s group : Bool) (B : Batch k b) :
    ‖centeredBatch s group B‖^2 =
      ‖meanDifference k s‖^2 + groupVariance group * ((b : ℝ)⁻¹ - (k : ℝ)⁻¹) := by
  have hmean := centered_groupMean k s group
  have hsplit : centeredBatch s group B =
      batchDeviation s group B + (groupMean k s group - poolMean k s) := by
    simp [centeredBatch, batchDeviation]
  have hortho : ⟪batchDeviation s group B, meanDifference k s⟫_ℝ = 0 := by
    rw [meanDifference, real_inner_smul_right, inner_sub_right]
    simp [inner_batchDeviation_groupMean hb hbk]
  have hnorm : ‖groupSign group • meanDifference k s‖ = ‖meanDifference k s‖ := by
    cases group <;> simp [groupSign]
  rw [hsplit, hmean, norm_add_sq_real, hnorm, real_inner_smul_right, hortho,
    batchDeviation_norm_sq hb hbk]
  ring

end GradientSelection.Witness.Network
