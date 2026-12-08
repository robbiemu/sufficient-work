module

public import KVReads.AttentionRefinement.Output
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Module.BigOperators
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The original weighted-RMS target and the five retained enclosures for a
particular emitted vector. A page index represents either the suffix or a tile. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

variable {P : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

noncomputable def weightedEnergy (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E) : ℝ :=
  mass fun c i ↦ w c i * ‖v c i‖ ^ 2

noncomputable def weightedRMS (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E) : ℝ :=
  Real.sqrt (weightedEnergy w v / mass w)

/-- A reported bound travels with the actual vector returned for this head. -/
def OutputBound (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E) (x : E) (U : ℝ) : Prop :=
  0 ≤ U ∧ ‖x - denseOutput w v‖ ≤ U * weightedRMS w v

variable {w lo hi : (c : P) → I c → ℝ} {v t : (c : P) → I c → E} {x : E} {A U : ℝ}

omit [NormedSpace ℝ E] in
theorem weightedEnergy_nonneg (hw : ∀ c i, 0 ≤ w c i) : 0 ≤ weightedEnergy w v :=
  Finset.sum_nonneg fun c _ ↦ Finset.sum_nonneg fun i _ ↦ mul_nonneg (hw c i) (sq_nonneg _)

/-- Dividing the numerator residual by the exact mass gives exactly the error at
the supplied vector. This equivalence includes zero original energy. -/
theorem residual_iff_weightedRMS (hz : 0 < mass w) :
    ‖numerator w v - mass w • x‖ ≤ U * Real.sqrt (mass w * weightedEnergy w v) ↔
      ‖x - denseOutput w v‖ ≤ U * weightedRMS w v := by
  have hres : numerator w v - mass w • x = mass w • (denseOutput w v - x) := by
    rw [smul_sub, denseOutput, smul_smul, mul_inv_cancel₀ hz.ne', one_smul]
  have hscale : mass w * weightedRMS w v = Real.sqrt (mass w * weightedEnergy w v) := by
    calc
      _ = Real.sqrt (mass w ^ 2) * Real.sqrt (weightedEnergy w v / mass w) := by
        rw [Real.sqrt_sq hz.le, weightedRMS]
      _ = Real.sqrt (mass w ^ 2 * (weightedEnergy w v / mass w)) :=
        (Real.sqrt_mul (sq_nonneg _) _).symm
      _ = _ := by congr 1; field_simp [hz.ne']
  rw [hres, norm_smul, Real.norm_eq_abs, abs_of_pos hz, norm_sub_rev (denseOutput w v) x,
    ← hscale, mul_left_comm U, mul_le_mul_iff_right₀ hz]

theorem sum_residualNumerator_eq (w : (c : P) → I c → ℝ) (v t : (c : P) → I c → E) :
    ∑ c, residualNumerator w v t c = numerator w v - numerator w t := by
  simp only [residualNumerator, numerator, smul_sub, Finset.sum_sub_distrib]

theorem numerator_weightGap_eq (w lo : (c : P) → I c → ℝ) (t : (c : P) → I c → E) :
    numerator (fun c i ↦ w c i - lo c i) t = numerator w t - numerator lo t := by
  simp only [numerator, sub_smul, Finset.sum_sub_distrib]

/-- The second term of the residual uses just the endpoint widths and one
reconstruction norm cap per block. -/
theorem weightGap_le (V : P → ℝ) (hlo : ∀ c i, lo c i ≤ w c i)
    (hhi : ∀ c i, w c i ≤ hi c i) (ht : ∀ c i, ‖t c i‖ ≤ V c) :
    ‖numerator (fun c i ↦ w c i - lo c i) t‖ ≤ ∑ c, V c * ∑ i, (hi c i - lo c i) := by
  unfold numerator
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun c _ ↦ ?_)
  rw [Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ ↦ ?_)
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (sub_nonneg.mpr (hlo c i)), mul_comm (V c)]
  exact mul_le_mul (sub_le_sub_right (hhi c i) _) (ht c i) (norm_nonneg _)
    (sub_nonneg.mpr ((hlo c i).trans (hhi c i)))

/-- Distance from an arbitrary machine mass to the true mass in its interval.
The machine mass itself can lie outside the interval. -/
theorem abs_mass_error_le {z loZ hiZ machineZ : ℝ} (hl : loZ ≤ z) (hh : z ≤ hiZ) :
    |machineZ - z| ≤ max (machineZ - loZ) (hiZ - machineZ) := by
  apply abs_le.mpr
  constructor
  · linarith [le_max_right (machineZ - loZ) (hiZ - machineZ)]
  · exact (sub_le_sub_left hl _).trans (le_max_left _ _)

/-- The data and inequalities supplied by the numerical checker for these
particular output words. The rolling value-error invariant is supplied separately. -/
structure EmissionEnclosure (w : (c : P) → I c → ℝ) (v t : (c : P) → I c → E)
    (x : E) (A U : ℝ) where
  lo : (c : P) → I c → ℝ
  hi : (c : P) → I c → ℝ
  blockNorm : P → ℝ
  lo_le : ∀ c i, lo c i ≤ w c i
  le_hi : ∀ c i, w c i ≤ hi c i
  norm_le : ∀ c i, ‖t c i‖ ≤ blockNorm c
  machineN : E
  machineZ : ℝ
  zLower : ℝ
  zUpper : ℝ
  qLower : ℝ
  zLower_nonneg : 0 ≤ zLower
  qLower_nonneg : 0 ≤ qLower
  zLower_le : zLower ≤ mass w
  le_zUpper : mass w ≤ zUpper
  qLower_le : qLower ≤ weightedEnergy w v
  scaleLower : ℝ
  scale_pos : 0 < scaleLower
  scale_le : scaleLower ≤ Real.sqrt (zLower * qLower)
  W : ℝ
  J : ℝ
  H : ℝ
  D : ℝ
  weight_gap_le : (∑ c, blockNorm c * ∑ i, (hi c i - lo c i)) ≤ W
  sum_rounding_le : ‖machineN - numerator lo t‖ ≤ J
  quotient_residual_le : ‖machineN - machineZ • x‖ ≤ H
  mass_error_le : max (machineZ - zLower) (zUpper - machineZ) ≤ D
  ratio_le : (A + W + J + H + D * ‖x‖) / scaleLower ≤ U

/-- Each of the five summands corresponds to one retained upper bound. The
quotient residual and the final mass term both use the returned vector `x`. -/
theorem emittedResidual_le (cert : EmissionEnclosure w v t x A U)
    (hA : ‖∑ c, residualNumerator w v t c‖ ≤ A) :
    ‖numerator w v - mass w • x‖ ≤ A + cert.W + cert.J + cert.H + cert.D * ‖x‖ := by
  have decomp : numerator w v - mass w • x =
      (∑ c, residualNumerator w v t c) + numerator (fun c i ↦ w c i - cert.lo c i) t +
        (numerator cert.lo t - cert.machineN) + (cert.machineN - cert.machineZ • x) +
        (cert.machineZ - mass w) • x := by
    rw [sum_residualNumerator_eq, numerator_weightGap_eq, sub_smul]
    abel
  rw [decomp]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · refine (norm_add_le _ _).trans (add_le_add ?_ cert.quotient_residual_le)
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · exact (norm_add_le _ _).trans (add_le_add hA
        ((weightGap_le _ cert.lo_le cert.le_hi cert.norm_le).trans cert.weight_gap_le))
    · rw [norm_sub_rev]
      exact cert.sum_rounding_le
  · rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_right
      ((abs_mass_error_le cert.zLower_le cert.le_zUpper).trans cert.mass_error_le) (norm_nonneg _)

/-- Lemma 6. Positive lower mass and energy scale, outward division and the
rolling invariant certify the actual candidate for this head. -/
theorem emitted_sound (cert : EmissionEnclosure w v t x A U) (hz : 0 < mass w)
    (hA : ‖∑ c, residualNumerator w v t c‖ ≤ A) : OutputBound w v x U := by
  have hshort := (emittedResidual_le cert hA).trans ((div_le_iff₀ cert.scale_pos).mp cert.ratio_le)
  have hU := nonneg_of_mul_nonneg_left ((norm_nonneg _).trans hshort) cert.scale_pos
  have hscale := cert.scale_le.trans (Real.sqrt_le_sqrt (mul_le_mul cert.zLower_le cert.qLower_le
    cert.qLower_nonneg (cert.zLower_nonneg.trans cert.zLower_le)))
  exact ⟨hU, (residual_iff_weightedRMS hz).mp (hshort.trans (mul_le_mul_of_nonneg_left hscale hU))⟩

/-- A common positive factor cancels in both the output and the weighted RMS. -/
theorem outputBound_rescale_iff (a : ℝ) (ha : 0 < a) :
    OutputBound (fun c i ↦ a * w c i) v x U ↔ OutputBound w v x U := by
  have hmass : mass (fun c i ↦ a * w c i) = a * mass w := by simp [mass, Finset.mul_sum]
  have henergy : weightedEnergy (fun c i ↦ a * w c i) v = a * weightedEnergy w v := by
    simp [weightedEnergy, mass, Finset.mul_sum, mul_assoc]
  have hnum : numerator (fun c i ↦ a * w c i) v = a • numerator w v := by
    simp [numerator, mul_smul, Finset.smul_sum]
  simp only [OutputBound, denseOutput, weightedRMS, hmass, henergy, hnum, mul_inv_rev, smul_smul,
    mul_assoc, inv_mul_cancel₀ ha.ne', mul_one, mul_div_mul_left _ _ ha.ne']

/-- A complete retry may change its shift while preserving the per-head certificate. -/
theorem outputBound_shift_iff (scores : (c : P) → I c → ℝ) (first second : ℝ) :
    OutputBound (fun c i ↦ Real.exp (scores c i - second)) v x U ↔
      OutputBound (fun c i ↦ Real.exp (scores c i - first)) v x U := by
  have hshift (c : P) (i : I c) : Real.exp (scores c i - second) =
      Real.exp (first - second) * Real.exp (scores c i - first) := by
    rw [← Real.exp_add]
    congr 1
    ring
  simp_rw [hshift]
  exact outputBound_rescale_iff _ (Real.exp_pos _)

end KVReads.RollingValue
