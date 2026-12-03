module

public import KVReads.Moments.History
public import KVReads.Research.ScoreFeatures.FiniteDuality

/-! K1b3, record d06a6722-40fc-4e3e-95fc-e533001e1ee5, lines 23–42.
The two sampling and duality lemmas below are imported from the retained proof.
A feature is a fixed continuous function of the *exact* score. The selected
finite grid may depend on the threshold and the feature family.
-/

@[expose] public section

namespace KFeatureBridge

open KVReads.Moments KVReads.Research.ScoreFeatures
open scoped BigOperators
noncomputable section

variable {d : ℕ} {a b : ℝ}

def weightedColumn (φ : C(Score a b, ℝ)) : C(Score a b, ℝ) :=
  ⟨fun s ↦ Real.exp (-(s : ℝ)) * φ s, by fun_prop⟩

def weightedFeatures (φ : Fin d → C(Score a b, ℝ)) :
    (Fin d → ℝ) →ₗ[ℝ] C(Score a b, ℝ) where
  toFun c := ∑ j, c j • weightedColumn (φ j)
  map_add' c e := by simp [add_smul, Finset.sum_add_distrib]
  map_smul' t c := by simp [Finset.smul_sum, mul_smul]

/-- Uniform distance to the span of the relative feature columns. -/
def featureError (φ : Fin d → C(Score a b, ℝ)) : ℝ :=
  Metric.infDist (1 : C(Score a b, ℝ)) (weightedFeatures φ).range

private def sample (S : Finset (Score a b)) :
    C(Score a b, ℝ) →ₗ[ℝ] (S → ℝ) where
  toFun f i := f i.1
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

private theorem exists_sample_norm (φ : Fin d → C(Score a b, ℝ))
    {η : ℝ} (hη : 0 ≤ η) (hη' : η < 1) :
    ∃ S : Finset (Score a b), η * featureError φ ≤
      ‖((sample S).comp (weightedFeatures φ)).range.mkQ 1‖ := by
  classical
  let T := weightedFeatures φ
  let V := Submodule.span ℝ {(1 : C(Score a b, ℝ))} ⊔ T.range
  obtain ⟨S, hS⟩ := exists_finite_norming V hη hη'
  let U := ((sample S).comp T).range
  refine ⟨S, ?_⟩
  have hquot : ‖U.mkQ 1‖ = Metric.infDist (1 : S → ℝ) (U : Set (S → ℝ)) :=
    QuotientAddGroup.norm_mk (S := U.toAddSubgroup) 1
  rw [show ((sample S).comp (weightedFeatures φ)).range = U from rfl, hquot]
  apply (Metric.le_infDist ⟨0, U.zero_mem⟩).2
  rintro y ⟨c, rfl⟩
  have hone : (1 : C(Score a b, ℝ)) ∈ V :=
    (show Submodule.span ℝ {(1 : C(Score a b, ℝ))} ≤ V from le_sup_left)
      (Submodule.subset_span (Set.mem_singleton _))
  have hTc : T c ∈ V := (show T.range ≤ V from le_sup_right) (Set.mem_range_self c)
  let f : V := ⟨1 - T c, V.sub_mem hone hTc⟩
  have hf : η * ‖f‖ ≤ ‖(1 : S → ℝ) - sample S (T c)‖ := by
    by_cases hz : f = 0
    · simp [hz]
    · obtain ⟨s, hs, hval⟩ := hS f hz
      exact hval.le.trans (norm_le_pi_norm ((1 : S → ℝ) - sample S (T c)) ⟨s, hs⟩)
  have hdist : featureError φ ≤ ‖f‖ :=
    (Metric.infDist_le_dist_of_mem (Set.mem_range_self c)).trans_eq (dist_eq_norm _ _)
  exact ((mul_le_mul_of_nonneg_left hdist hη).trans hf).trans_eq (dist_eq_norm _ _).symm

/-- Every strict threshold below the uniform error admits signed masses on
some finite grid. The masses annihilate *every supplied feature* exactly.
Row multiplicities have yet to be chosen at this stage. -/
theorem exists_feature_grid_weights (φ : Fin d → C(Score a b, ℝ))
    {t : ℝ} (ht : 0 ≤ t) (htE : t < featureError φ) :
    ∃ (S : Finset (Score a b)) (w : S → ℝ),
      (∀ j, ∑ i, w i * φ j i.1 = 0) ∧
      (∑ i, |w i| * Real.exp (i.1 : ℝ)) ≤ 1 ∧
      t < ∑ i, w i * Real.exp (i.1 : ℝ) := by
  classical
  obtain ⟨u, htu, huE⟩ := exists_between htE
  have hE : 0 < featureError φ := ht.trans_lt htE
  obtain ⟨S, hS⟩ := exists_sample_norm φ
    (div_nonneg (ht.trans htu.le) hE.le) ((div_lt_one hE).2 huE)
  rw [div_mul_cancel₀ _ hE.ne'] at hS
  let T := (sample S).comp (weightedFeatures φ)
  obtain ⟨z, hnull, hmass, hz⟩ := finite_dual_witness T.range (1 : S → ℝ)
  let w (i : S) := z i * Real.exp (-(i.1 : ℝ))
  have hsign (i : S) : w i * Real.exp (i.1 : ℝ) = z i := by
    simp [w, Real.exp_neg]
  have habs (i : S) : |w i| * Real.exp (i.1 : ℝ) = |z i| := by
    simpa [abs_mul, abs_of_pos (Real.exp_pos _)] using congrArg abs (hsign i)
  refine ⟨S, w, ?_, ?_, ?_⟩
  · intro j
    have hcol : (fun i : S ↦ weightedColumn (φ j) i.1) ∈ T.range := by
      refine ⟨Pi.single j 1, ?_⟩
      ext i
      change weightedFeatures φ (Pi.single j 1) i.1 = _
      simp [weightedFeatures, Pi.single_apply]
    simpa [w, weightedColumn, mul_assoc] using hnull _ hcol
  · simpa only [habs] using hmass
  · simp only [hsign]
    exact htu.trans_le (hS.trans_eq (by simpa using hz.symm))

end
end KFeatureBridge

#print axioms KFeatureBridge.exists_feature_grid_weights
