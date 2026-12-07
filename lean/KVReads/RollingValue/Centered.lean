module

public import KVReads.AttentionRefinement.PageResidual
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Seal-time certificates for the coarse reconstruction corrected by the stored mean,
and for the complete reconstruction. The weight intervals are supplied by each query. -/

@[expose] public section

open scoped BigOperators Matrix.Norms.L2Operator
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

variable {I D : Type*} [Fintype I]

/-- Subtracting the stored center translates the residual mean by exactly that center. -/
theorem pageMean_sub_const [Nonempty I] (e : I → EuclideanSpace ℝ D) (m : EuclideanSpace ℝ D) :
    pageMean (fun i ↦ e i - m) = pageMean e - m := by
  have hn : (Fintype.card I : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  simp [pageMean, Finset.sum_sub_distrib, smul_sub, ← Nat.cast_smul_eq_nsmul ℝ, smul_smul, hn]

/-- Translating all residuals leaves the centered rows, and hence their spectral norm, fixed. -/
theorem centeredRows_sub_const [Nonempty I] (e : I → EuclideanSpace ℝ D) (m : EuclideanSpace ℝ D) :
    centeredRows (fun i ↦ e i - m) = centeredRows e := by
  ext i j
  change ((e i - m) - pageMean (fun k ↦ e k - m)) j = (e i - pageMean e) j
  rw [pageMean_sub_const, sub_sub_sub_cancel_right]

section MeanEnclosure

variable [Fintype D]

/-- A coordinate box about a computed mean encloses its Euclidean distance to the stored center. -/
theorem meanRadius_of_box (μ approx center : EuclideanSpace ℝ D) (rad : D → ℝ)
    (hbox : ∀ j, |μ j - approx j| ≤ rad j) :
    ‖μ - center‖ ≤ ‖WithLp.toLp 2 (fun j ↦ |approx j - center j| + rad j)‖ := by
  apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [EuclideanSpace.real_norm_sq_eq, EuclideanSpace.real_norm_sq_eq]
  apply Finset.sum_le_sum
  intro j _
  change (μ j - center j) ^ 2 ≤ (|approx j - center j| + rad j) ^ 2
  have hj : |μ j - center j| ≤ |approx j - center j| + rad j := by
    calc
      _ = |(μ j - approx j) + (approx j - center j)| := by rw [sub_add_sub_cancel]
      _ ≤ _ := (abs_add_le _ _).trans (by linarith [hbox j])
  rw [← sq_abs (μ j - center j)]
  exact (sq_le_sq₀ (abs_nonneg _) ((abs_nonneg _).trans hj)).2 hj

end MeanEnclosure

variable [Fintype D] [DecidableEq D]

/-- A receipt is tied to the original, coarse-prefix and complete values of one sealed tile. -/
structure SealBounds (v c f : I → EuclideanSpace ℝ D) where
  lowerEnergy : I → ℝ
  rowRadius : I → ℝ
  center : EuclideanSpace ℝ D
  centerRadius : ℝ
  spectralRadius : ℝ
  energy_nonneg : ∀ i, 0 ≤ lowerEnergy i
  energy_le : ∀ i, lowerEnergy i ≤ ‖v i‖ ^ 2
  row_le : ∀ i, ‖v i - f i‖ ≤ rowRadius i
  mean_le : ‖pageMean (fun i ↦ v i - c i) - center‖ ≤ centerRadius
  spectral_le : ‖centeredRows (fun i ↦ v i - c i)‖ ≤ spectralRadius

variable {v c f : I → EuclideanSpace ℝ D}

/-- The seal fields instantiate the existing page witness for precisely the represented rows. -/
noncomputable def SealBounds.correctedWitness [Nonempty I] (s : SealBounds v c f) :
    PageWitness (fun i ↦ v i - (c i + s.center)) where
  meanCap := s.centerRadius
  spectralCap := s.spectralRadius
  mean_le := by simpa only [← sub_sub, pageMean_sub_const] using s.mean_le
  spectral_le := by simpa only [← sub_sub, centeredRows_sub_const] using s.spectral_le

noncomputable def SealBounds.coarseCap (s : SealBounds v c f) (lo hi : I → ℝ) (b : ℝ) : ℝ :=
  s.centerRadius * (∑ i, hi i) + s.spectralRadius * ‖endpointDistances lo hi b‖

noncomputable def SealBounds.completeCap (s : SealBounds v c f) (hi : I → ℝ) : ℝ :=
  ∑ i, hi i * s.rowRadius i

omit [Fintype I] in
/-- The interval radius used by the library equals the largest absolute endpoint deviation. -/
theorem endpointDistance_eq_max_abs (lo hi : I → ℝ) (b : ℝ) (i : I) (h : lo i ≤ hi i) :
    endpointDistances lo hi b i = max |lo i - b| |hi i - b| := by
  change max (b - lo i) (hi i - b) = _
  apply le_antisymm
  · apply max_le
    · rw [← neg_sub]
      exact (neg_le_abs _).trans (le_max_left _ _)
    · exact (le_abs_self _).trans (le_max_right _ _)
  · apply max_le <;> apply abs_le.mpr <;> constructor <;>
      linarith [le_max_left (b - lo i) (hi i - b), le_max_right (b - lo i) (hi i - b)]

/-- The center corrects the decoded coarse prefix before its weighted error is bounded. -/
theorem coarseResidual_le_interval [Nonempty I] (s : SealBounds v c f) (w lo hi : I → ℝ) (b : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hlo : ∀ i, lo i ≤ w i) (hhi : ∀ i, w i ≤ hi i) :
    ‖∑ i, w i • (v i - (c i + s.center))‖ ≤ s.coarseCap lo hi b :=
  pageResidual_le_interval w lo hi _ s.correctedWitness b hw hlo hhi

theorem completeResidual_le_rows (s : SealBounds v c f) (w hi : I → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hhi : ∀ i, w i ≤ hi i) :
    ‖∑ i, w i • (v i - f i)‖ ≤ s.completeCap hi :=
  pageResidual_le_rows w hi _ _ hw hhi s.row_le

theorem lowerMassEnergy_le (s : SealBounds v c f) (w lo : I → ℝ)
    (hlo₀ : ∀ i, 0 ≤ lo i) (hlo : ∀ i, lo i ≤ w i) :
    (∑ i, lo i) ≤ ∑ i, w i ∧ (∑ i, lo i * s.lowerEnergy i) ≤ ∑ i, w i * ‖v i‖ ^ 2 :=
  ⟨Finset.sum_le_sum fun i _ ↦ hlo i, Finset.sum_le_sum fun i _ ↦
    mul_le_mul (hlo i) (s.energy_le i) (s.energy_nonneg i) ((hlo₀ i).trans (hlo i))⟩

section ExactComplete

variable {E : Type*} [NormedAddCommGroup E]

/-- Weighted Cauchy–Schwarz in the original-value energy, including a zero-energy tile. -/
theorem weightedRowNorm_le_sqrt (w : I → ℝ) (v : I → E) (hw : ∀ i, 0 ≤ w i) :
    ∑ i, w i * ‖v i‖ ≤ Real.sqrt ((∑ i, w i) * ∑ i, w i * ‖v i‖ ^ 2) := by
  apply Real.le_sqrt_of_sq_le
  exact Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ (fun i _ ↦ hw i)
    (fun i _ ↦ mul_nonneg (hw i) (sq_nonneg _)) (fun _ _ ↦ le_of_eq (by ring))

/-- Exact complete-mode charge from the writer's relative row contract. -/
theorem completeCost_le_budget (w : I → ℝ) (v f : I → E) {η : ℝ} (hη : 0 ≤ η)
    (hw : ∀ i, 0 ≤ w i) (hrow : ∀ i, ‖v i - f i‖ ≤ η * ‖v i‖) :
    ∑ i, w i * ‖v i - f i‖ ≤ η * Real.sqrt ((∑ i, w i) * ∑ i, w i * ‖v i‖ ^ 2) := by
  calc
    _ ≤ ∑ i, η * (w i * ‖v i‖) := Finset.sum_le_sum fun i _ ↦
      (mul_le_mul_of_nonneg_left (hrow i) (hw i)).trans_eq (by ring)
    _ = η * ∑ i, w i * ‖v i‖ := (Finset.mul_sum ..).symm
    _ ≤ _ := mul_le_mul_of_nonneg_left (weightedRowNorm_le_sqrt w v hw) hη

end ExactComplete
end KVReads.RollingValue
