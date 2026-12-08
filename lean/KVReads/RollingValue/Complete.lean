module

public import KVReads.RollingValue.Emission
public import KVReads.RollingValue.Centered
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Complete-code recovery on the same original operands, including the complete
stream's alternative proposal of the zero vector on small nonzero support. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

variable {P : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {w hi : (c : P) → I c → ℝ} {v f : (c : P) → I c → E} {x : E} {η u : ℝ}

theorem norm_numerator_le_rows (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E)
    (hw : ∀ c i, 0 ≤ w c i) : ‖numerator w v‖ ≤ ∑ c, ∑ i, w c i * ‖v c i‖ := by
  unfold numerator
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun c _ ↦ ?_)
  refine (norm_sum_le _ _).trans_eq (Finset.sum_congr rfl fun i _ ↦ ?_)
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw c i)]

/-- Flattening the page partition lets the complete reader use exactly the same
weighted Cauchy–Schwarz bound as an individual complete tile. -/
theorem completeNumeratorError_le (hw : ∀ c i, 0 ≤ w c i) (hη : 0 ≤ η)
    (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖) :
    ‖numerator w v - numerator w f‖ ≤ η * Real.sqrt (mass w * weightedEnergy w v) := by
  rw [← sum_residualNumerator_eq]
  refine (norm_numerator_le_rows w (fun c i ↦ v c i - f c i) hw).trans ?_
  simpa only [weightedEnergy, mass, Fintype.sum_sigma] using completeCost_le_budget
    (fun s : Sigma I ↦ w s.1 s.2) (fun s ↦ v s.1 s.2) (fun s ↦ f s.1 s.2)
    hη (fun s ↦ hw s.1 s.2) (fun s ↦ hrow s.1 s.2)

omit [NormedSpace ℝ E] in
theorem completeEnergy_le (hw : ∀ c i, 0 ≤ w c i)
    (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖) :
    weightedEnergy w f ≤ (1 + η) ^ 2 * weightedEnergy w v := by
  have hnorm (c : P) (i : I c) : ‖f c i‖ ≤ (1 + η) * ‖v c i‖ := by
    have hd := norm_sub_norm_le (f c i) (v c i)
    rw [norm_sub_rev] at hd
    linarith [hrow c i]
  simp only [weightedEnergy, mass, Finset.mul_sum]
  refine Finset.sum_le_sum fun c _ ↦ Finset.sum_le_sum fun i _ ↦ ?_
  calc
    _ ≤ w c i * ((1 + η) * ‖v c i‖) ^ 2 :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) (hnorm c i) _) (hw c i)
    _ = _ := by ring

/-- Lemma 7. A certificate on complete-code values transfers to the original
values for the same candidate `x`. -/
theorem completeTransfer_sound (hw : ∀ c i, 0 ≤ w c i) (hz : 0 < mass w) (hη : 0 ≤ η)
    (hu : 0 ≤ u) (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖)
    (hfull : ‖numerator w f - mass w • x‖ ≤ u * Real.sqrt (mass w * weightedEnergy w f)) :
    OutputBound w v x (η + (1 + η) * u) := by
  have hc : 0 ≤ 1 + η := by linarith
  have hscale : Real.sqrt (mass w * weightedEnergy w f) ≤
      (1 + η) * Real.sqrt (mass w * weightedEnergy w v) := by
    calc
      _ ≤ Real.sqrt (mass w * ((1 + η) ^ 2 * weightedEnergy w v)) :=
        Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left (completeEnergy_le hw hrow) hz.le)
      _ = Real.sqrt ((1 + η) ^ 2 * (mass w * weightedEnergy w v)) := by congr 1; ring
      _ = _ := by rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hc]
  refine ⟨add_nonneg hη (mul_nonneg hc hu), (residual_iff_weightedRMS hz).mp ?_⟩
  calc
    _ = ‖(numerator w v - numerator w f) + (numerator w f - mass w • x)‖ := by
      rw [sub_add_sub_cancel]
    _ ≤ ‖numerator w v - numerator w f‖ + ‖numerator w f - mass w • x‖ := norm_add_le _ _
    _ ≤ η * Real.sqrt (mass w * weightedEnergy w v) +
        u * ((1 + η) * Real.sqrt (mass w * weightedEnergy w v)) :=
      add_le_add (completeNumeratorError_le hw hη hrow) (hfull.trans (mul_le_mul_of_nonneg_left hscale hu))
    _ = _ := by ring

/-- In particular, the emitted-vector checker can supply the complete-code bound. -/
theorem completeTransfer_of_outputBound (hw : ∀ c i, 0 ≤ w c i) (hz : 0 < mass w) (hη : 0 ≤ η)
    (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖) (hfull : OutputBound w f x u) :
    OutputBound w v x (η + (1 + η) * u) :=
  completeTransfer_sound hw hz hη hfull.1 hrow ((residual_iff_weightedRMS hz).mpr hfull.2)

omit [Fintype P] [∀ c, Fintype (I c)] [NormedSpace ℝ E] in
theorem originals_zero_of_complete_zero (hη : η < 1)
    (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖) (hf : ∀ c i, f c i = 0) :
    ∀ c i, v c i = 0 := by
  intro c i
  have h := hrow c i
  rw [hf c i, sub_zero] at h
  by_contra hv
  exact (not_le_of_gt ((mul_lt_mul_of_pos_right hη (norm_pos_iff.mpr hv)).trans_eq (one_mul _))) h

theorem zeroComplete_sound (hη : η < 1) (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖)
    (hf : ∀ c i, f c i = 0) : OutputBound w v 0 0 := by
  have hv := originals_zero_of_complete_zero hη hrow hf
  exact ⟨le_refl _, by simp [denseOutput, numerator, hv]⟩

omit [NormedSpace ℝ E] in
/-- With strictly positive weights, original energy vanishes exactly when every value vanishes. -/
theorem weightedEnergy_zero_iff (hw : ∀ c i, 0 < w c i) :
    weightedEnergy w v = 0 ↔ ∀ c i, v c i = 0 := by
  constructor
  · intro h c i
    have ht (a : P) (j : I a) := mul_nonneg (hw a j).le (sq_nonneg ‖v a j‖)
    have hc := (Finset.sum_eq_zero_iff_of_nonneg
      (fun a (_ : a ∈ Finset.univ) ↦ Finset.sum_nonneg fun j _ ↦ ht a j)).mp h c (Finset.mem_univ _)
    have hi := (Finset.sum_eq_zero_iff_of_nonneg (fun j (_ : j ∈ Finset.univ) ↦ ht c j)).mp
      hc i (Finset.mem_univ _)
    simpa [(hw c i).ne'] using hi
  · intro hv
    simp [weightedEnergy, mass, hv]

/-- Restrict the weights to rows with a nonzero complete reconstruction. -/
noncomputable def supportWeight (w : (c : P) → I c → ℝ) (f : (c : P) → I c → E)
    (c : P) (i : I c) : ℝ := by
  classical
  exact if f c i = 0 then 0 else w c i

noncomputable def supportMass (w : (c : P) → I c → ℝ) (f : (c : P) → I c → E) : ℝ :=
  mass (supportWeight w f)

omit [Fintype P] [∀ c, Fintype (I c)] [NormedSpace ℝ E] in
theorem supportWeight_nonneg (hw : ∀ c i, 0 ≤ w c i) (c : P) (i : I c) :
    0 ≤ supportWeight w f c i := by
  by_cases hf : f c i = 0 <;> simp [supportWeight, hf, hw]

omit [NormedSpace ℝ E] in
theorem supportMass_nonneg (hw : ∀ c i, 0 ≤ w c i) : 0 ≤ supportMass w f :=
  Finset.sum_nonneg fun c _ ↦ Finset.sum_nonneg fun i _ ↦ supportWeight_nonneg hw c i

omit [NormedSpace ℝ E] in
theorem supportMass_le_mass (hw : ∀ c i, 0 ≤ w c i) : supportMass w f ≤ mass w :=
  mass_mono _ _ fun c i ↦ by by_cases hf : f c i = 0 <;> simp [supportWeight, hf, hw]

/-- Cauchy–Schwarz with restricted weights uses only the mass on nonzero rows.
The numerator and the complete energy are unchanged by the restriction. -/
theorem completeNumerator_le_support (hw : ∀ c i, 0 ≤ w c i) :
    ‖numerator w f‖ ≤ Real.sqrt (supportMass w f * weightedEnergy w f) := by
  have hrowN (c : P) (i : I c) : supportWeight w f c i • f c i = w c i • f c i := by
    by_cases hf : f c i = 0 <;> simp [supportWeight, hf]
  have hrowQ (c : P) (i : I c) :
      supportWeight w f c i * ‖f c i‖ ^ 2 = w c i * ‖f c i‖ ^ 2 := by
    by_cases hf : f c i = 0 <;> simp [supportWeight, hf]
  have hN : numerator (supportWeight w f) f = numerator w f := by simp only [numerator, hrowN]
  rw [← hN]
  refine (norm_numerator_le_rows _ _ (supportWeight_nonneg hw)).trans ?_
  simpa only [Fintype.sum_sigma, supportMass, weightedEnergy, mass, hrowQ] using
    weightedRowNorm_le_sqrt (fun s : Sigma I ↦ supportWeight w f s.1 s.2)
      (fun s ↦ f s.1 s.2) (fun s ↦ supportWeight_nonneg hw s.1 s.2)

omit [NormedSpace ℝ E] in
/-- The stream can enclose the support fraction using upper endpoints restricted
to the decoded support and a positive lower endpoint for total mass. -/
theorem supportRatio_le_of_endpoints {zLower : ℝ} (hw : ∀ c i, 0 ≤ w c i)
    (hhi : ∀ c i, w c i ≤ hi c i) (hlpos : 0 < zLower) (hl : zLower ≤ mass w) :
    Real.sqrt (supportMass w f / mass w) ≤ Real.sqrt (min 1 (supportMass hi f / zLower)) := by
  have hz := hlpos.trans_le hl
  have hsup : supportMass w f ≤ supportMass hi f :=
    mass_mono _ _ fun c i ↦ by by_cases hf : f c i = 0 <;> simp [supportWeight, hf, hhi]
  apply Real.sqrt_le_sqrt
  exact le_min ((div_le_one₀ hz).mpr (supportMass_le_mass hw))
    (div_le_div₀ ((supportMass_nonneg (f := f) hw).trans hsup) hsup hlpos hl)

/-- A support bound certifies the zero vector specifically, including empty support. -/
theorem smallSupport_zero_residual (hw : ∀ c i, 0 ≤ w c i) (hz : 0 < mass w)
    (hu : Real.sqrt (supportMass w f / mass w) ≤ u) :
    ‖numerator w f - mass w • (0 : E)‖ ≤ u * Real.sqrt (mass w * weightedEnergy w f) := by
  have hfactor : Real.sqrt (supportMass w f * weightedEnergy w f) =
      Real.sqrt (supportMass w f / mass w) * Real.sqrt (mass w * weightedEnergy w f) := by
    rw [← Real.sqrt_mul (div_nonneg (supportMass_nonneg hw) hz.le)]
    congr 1
    field_simp [hz.ne']
  simpa only [smul_zero, sub_zero] using ((completeNumerator_le_support hw).trans_eq hfactor).trans
    (mul_le_mul_of_nonneg_right hu (Real.sqrt_nonneg _))

theorem smallSupport_zero_sound (hw : ∀ c i, 0 ≤ w c i) (hz : 0 < mass w) (hη : 0 ≤ η)
    (hrow : ∀ c i, ‖v c i - f c i‖ ≤ η * ‖v c i‖)
    (hu : Real.sqrt (supportMass w f / mass w) ≤ u) : OutputBound w v 0 (η + (1 + η) * u) :=
  completeTransfer_sound hw hz hη ((Real.sqrt_nonneg _).trans hu) hrow (smallSupport_zero_residual hw hz hu)

end KVReads.RollingValue
