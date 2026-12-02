module

public import KVReads.Moments.Approximation
public import KVReads.Research.ScoreFeatures.FiniteDuality

/-! Finite signed weights with exact null moments and nearly extremal exponential sum. -/

@[expose] public section

namespace KVReads.Research.ScoreFeatures

open KVReads.Moments
open scoped BigOperators
noncomputable section

private def sample {a b : ℝ} (S : Finset (Score a b)) : C(Score a b, ℝ) →ₗ[ℝ] (S → ℝ) where
  toFun f i := f i.1
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- Finite uniform approximation errors approach the full interval error. -/
private theorem exists_sample_norm {r : ℕ} {a b η : ℝ} (hη : 0 ≤ η) (hη' : η < 1) :
    ∃ S : Finset (Score a b),
      η * bestError r a b ≤ ‖((sample S).comp (weightedPolynomial r a b)).range.mkQ 1‖ := by
  classical
  let T := weightedPolynomial r a b
  let V := Submodule.span ℝ {(1 : C(Score a b, ℝ))} ⊔ T.range
  obtain ⟨S, hS⟩ := exists_finite_norming V hη hη'
  let U := ((sample S).comp T).range
  refine ⟨S, ?_⟩
  have hquot : ‖U.mkQ 1‖ = Metric.infDist (1 : S → ℝ) (U : Set (S → ℝ)) :=
    QuotientAddGroup.norm_mk (S := U.toAddSubgroup) 1
  rw [show ((sample S).comp (weightedPolynomial r a b)).range = U from rfl, hquot]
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
  exact ((mul_le_mul_of_nonneg_left (bestError_le c) hη).trans hf).trans_eq (dist_eq_norm _ _).symm

/-- The signed masses jointly annihilate all reported monomials. Their exponentially weighted
total variation is at most one, and their signed exponential sum exceeds any threshold below
the interval minimax error. -/
theorem exists_grid_weights {r : ℕ} {a b t : ℝ} (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ (S : Finset (Score a b)) (w : S → ℝ),
      (∀ j : Fin (r + 1), ∑ i, w i * (i.1.1) ^ (j : ℕ) = 0) ∧
      (∑ i, |w i| * Real.exp i.1.1) ≤ 1 ∧ t < ∑ i, w i * Real.exp i.1.1 := by
  classical
  obtain ⟨u, htu, huE⟩ := exists_between htE
  have hE : 0 < bestError r a b := ht.trans_lt htE
  obtain ⟨S, hS⟩ := exists_sample_norm (r := r) (a := a) (b := b)
    (div_nonneg (ht.trans htu.le) hE.le) ((div_lt_one hE).2 huE)
  rw [div_mul_cancel₀ _ hE.ne'] at hS
  let T := (sample S).comp (weightedPolynomial r a b)
  obtain ⟨d, hnull, hmass, hd⟩ := finite_dual_witness T.range (1 : S → ℝ)
  let w (i : S) := d i * Real.exp (-i.1.1)
  have hsign (i : S) : w i * Real.exp i.1.1 = d i := by
    simp [w, Real.exp_neg]
  have habs (i : S) : |w i| * Real.exp i.1.1 = |d i| := by
    simpa [abs_mul, abs_of_pos (Real.exp_pos _)] using congrArg abs (hsign i)
  refine ⟨S, w, ?_, ?_, ?_⟩
  · intro j
    have hcol : (fun i : S ↦ Real.exp (-i.1.1) * i.1.1 ^ (j : ℕ)) ∈ T.range := by
      refine ⟨Pi.single j 1, ?_⟩
      ext i
      change weightedPolynomial r a b (Pi.single j 1) i.1 = _
      simp [weightedPolynomial_apply, polyValue, Pi.single_apply]
    simpa [w, mul_assoc] using hnull _ hcol
  · simpa only [habs] using hmass
  · simp only [hsign]
    exact htu.trans_le (hS.trans_eq (by simpa using hd.symm))

end
end KVReads.Research.ScoreFeatures
