module

public import KVReads.Moments.Alternation.Perturbation
public import KVReads.Moments.Alternation.Separator
public import KVReads.Moments.Interval

/-! A best relative polynomial approximation has an alternating sequence of extrema. -/

@[expose] public section

namespace KVReads.Moments

noncomputable section

/-- The weighted residual of a best degree-r polynomial with positive error attains its
maximum magnitude at r+2 ordered points with alternating signs. -/
theorem bestError_alternates {r : ℕ} {a b : ℝ} {c : Coeff r}
    (hc : relativeError a b c = bestError r a b) (hE : 0 < bestError r a b) :
    ∃ s : Fin (r + 2) → Score a b, StrictMono (fun i ↦ (s i : ℝ)) ∧
      ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧
        ∀ i, 1 - Real.exp (-(s i : ℝ)) * polyValue c (s i : ℝ) =
          (σ * (-1 : ℝ) ^ (i : ℕ)) * bestError r a b := by
  let residual (x : ℝ) := 1 - Real.exp (-x) * polyValue c x
  let extrema (σ : ℝ) := Set.Icc a b ∩ {x | residual x = σ * bestError r a b}
  let P := extrema 1
  let N := extrema (-1)
  let f : C(Score a b, ℝ) := 1 - weightedPolynomial r a b c
  have hf (z : Score a b) : f z = residual (z : ℝ) := by
    simp [f, residual, weightedPolynomial_apply]
  have hnorm : ‖f‖ = bestError r a b := hc
  have hcont : Continuous residual := by
    dsimp [residual, polyValue]
    fun_prop
  have hcompact (σ : ℝ) : IsCompact (extrema σ) :=
    isCompact_Icc.inter_right (isClosed_eq hcont continuous_const)
  have hdisj : Disjoint P N := Set.disjoint_left.mpr fun x hxP hxN ↦ by
    have hp : residual x = 1 * bestError r a b := hxP.2
    have hn : residual x = -1 * bestError r a b := hxN.2
    linarith
  have hchain : ∃ x : Fin (r + 2) → ℝ, AlternatingFrom P N x ∨ AlternatingFrom N P x := by
    by_contra hn
    obtain ⟨p, hp, hpositive, hnegative⟩ :=
      exists_separator_of_no_alternation (hcompact 1) (hcompact (-1)) hdisj hn
    have hdegree : p ∈ Polynomial.degreeLT ℝ (r + 1) := by
      rwa [Polynomial.degreeLT_succ_eq_degreeLE, Polynomial.mem_degreeLE,
        ← Polynomial.natDegree_le_iff_degree_le]
    let d := Polynomial.degreeLTEquiv ℝ (r + 1) ⟨p, hdegree⟩
    let g := weightedPolynomial r a b d
    have hg (z : Score a b) : g z = Real.exp (-(z : ℝ)) * p.eval (z : ℝ) := by
      rw [weightedPolynomial_apply, polyValue_polynomial]
    have hextremum (σ : ℝ) (z : Score a b) (hz : f z = σ * ‖f‖) :
        (z : ℝ) ∈ extrema σ := by
      refine ⟨z.2, ?_⟩
      change residual (z : ℝ) = σ * bestError r a b
      rwa [← hf z, ← hnorm]
    have hpos (z : Score a b) (hz : f z = ‖f‖) : 0 < g z := by
      rw [hg]
      exact mul_pos (Real.exp_pos _) (hpositive z (hextremum 1 z (by simpa using hz)))
    have hneg (z : Score a b) (hz : f z = -‖f‖) : g z < 0 := by
      rw [hg]
      exact mul_neg_of_pos_of_neg (Real.exp_pos _)
        (hnegative z (hextremum (-1) z (by simpa using hz)))
    obtain ⟨ε, _, hsmaller⟩ := exists_smaller_residual f g (hnorm.symm ▸ hE) hpos hneg
    have herr : relativeError a b (c + ε • d) = ‖f - ε • g‖ := by
      simp only [relativeError, map_add, map_smul, sub_add_eq_sub_sub, f, g]
    exact (bestError_le (c + ε • d)).not_gt (by rwa [herr, ← hnorm])
  obtain ⟨x, hx⟩ := hchain
  obtain ⟨σ, hσ, hAlt⟩ : ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧
      AlternatingFrom (extrema σ) (extrema (-σ)) x := by
    rcases hx with h | h
    · exact ⟨1, .inl rfl, h⟩
    · exact ⟨-1, .inr rfl, by simpa [P, N] using h⟩
  have hval (i : Fin (r + 2)) : x i ∈ extrema (σ * (-1 : ℝ) ^ (i : ℕ)) := by
    rw [neg_one_pow_eq_ite]
    by_cases hi : Even (i : ℕ)
    · simpa only [ite_eq_left hi, mul_one] using hAlt.2 i
    · simpa only [ite_eq_right hi, mul_neg, mul_one] using hAlt.2 i
  exact ⟨fun i ↦ ⟨x i, (hval i).1⟩, hAlt.1, σ, hσ, fun i ↦ (hval i).2⟩

/-- On a positive-width score interval a minimizer has r+2 alternating extrema.
The magnitude is strictly positive. -/
theorem bestError_alternates_on_interval {r : ℕ} {a b : ℝ} {c : Coeff r}
    (hab : a < b) (hc : relativeError a b c = bestError r a b) :
    ∃ s : Fin (r + 2) → Score a b, StrictMono (fun i ↦ (s i : ℝ)) ∧
      ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧
        ∀ i, 1 - Real.exp (-(s i : ℝ)) * polyValue c (s i : ℝ) =
          (σ * (-1 : ℝ) ^ (i : ℕ)) * bestError r a b :=
  bestError_alternates hc (bestError_pos hab)

end
end KVReads.Moments
