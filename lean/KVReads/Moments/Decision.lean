module

public import KVReads.Moments.History

/-! The decision lower bound uses the same proposed answer on two indistinguishable histories. -/

@[expose] public section

namespace KVReads.Moments

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem exists_unit_direction [Nontrivial E] : ∃ e : E, ‖e‖ = 1 :=
  exists_norm_eq E zero_le_one

theorem two_point_radius_le (x y : E) {M : ℝ} (hM : 0 ≤ M) :
    ‖y‖ / M + ‖y‖ / M ≤ ‖x - y‖ / M + ‖x - (-y)‖ / M := by
  have h := norm_add_le (y - x) (x - (-y))
  rw [sub_add_sub_cancel, sub_neg_eq_add, ← two_smul ℝ y, norm_smul, Real.norm_two,
    norm_sub_rev y x] at h
  rw [← add_div, ← add_div]
  exact div_le_div_of_nonneg_right (by linarith) hM

/-- At least one of the two indistinguishable histories exceeds a tolerance below
their normalized half-separation. -/
theorem lt_normalizedLoss_or_opposite {r : ℕ} {a b t : ℝ}
    (A : Observation r a b E → E) (H : History a b E)
    (hobs : H.opposite.observe r = H.observe r) (hM : 0 < H.scale)
    (hgap : t < ‖H.output‖ / H.scale) :
    t < normalizedLoss A H ∨ t < normalizedLoss A H.opposite := by
  have htri := two_point_radius_le (A (H.observe r)) H.output hM.le
  by_contra! low
  rcases low with ⟨h₁, h₂⟩
  simp only [normalizedLoss, History.opposite_output, History.opposite_scale, hobs] at h₁ h₂
  linarith

theorem exists_hard_history_of_pair {r : ℕ} {a b t : ℝ}
    (A : Observation r a b E → E) (H : History a b E)
    (hobs : H.opposite.observe r = H.observe r) (hM : 0 < H.scale)
    (hgap : t < ‖H.output‖ / H.scale) :
    ∃ G : History a b E, 0 < G.scale ∧ t < normalizedLoss A G := by
  rcases lt_normalizedLoss_or_opposite A H hobs hM hgap with h | h
  · exact ⟨H, hM, h⟩
  · exact ⟨H.opposite, H.opposite_scale.symm ▸ hM, h⟩

/-- Some polynomial estimator achieves the minimum uniform relative approximation error. -/
theorem best_polynomial_estimator (r : ℕ) (a b : ℝ) :
    ∃ c : Coeff r, ∀ H : History a b E, 0 < H.scale →
      normalizedLoss (polynomialEstimator c) H ≤ bestError r a b := by
  obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
  exact ⟨c, fun H hM ↦ (polynomialEstimator_le c H hM).trans_eq hc⟩

/-- Once every smaller tolerance has a hard history, the polynomial estimator is minimax. -/
theorem sharpMinimax_isLeast_of_hard_history (r : ℕ) (a b : ℝ)
    (hard : ∀ (A : Observation r a b E → E) (t : ℝ), 0 ≤ t → t < bestError r a b →
      ∃ H : History a b E, 0 < H.scale ∧ t < normalizedLoss A H) :
    IsLeast {t : ℝ | 0 ≤ t ∧ ∃ A : Observation r a b E → E,
      ∀ H : History a b E, 0 < H.scale → normalizedLoss A H ≤ t} (bestError r a b) := by
  obtain ⟨c, hc⟩ := best_polynomial_estimator (E := E) r a b
  refine ⟨⟨bestError_nonneg, polynomialEstimator c, hc⟩, ?_⟩
  rintro t ⟨ht, A, hA⟩
  by_contra! hsmall
  obtain ⟨H, hM, hgap⟩ := hard A t ht hsmall
  exact hgap.not_ge (hA H hM)

end KVReads.Moments
