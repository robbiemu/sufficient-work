module

public import KVReads.Moments.Replication

/-! The decision lower bound uses the same proposed answer on two indistinguishable histories. -/

@[expose] public section

namespace KVReads.Moments

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem exists_unit_direction [Nontrivial E] : ∃ e : E, ‖e‖ = 1 := by
  obtain ⟨z, hz⟩ := exists_ne (0 : E)
  refine ⟨‖z‖⁻¹ • z, ?_⟩
  simp [norm_smul, hz]

theorem two_point_radius_le (x y : E) {M : ℝ} (hM : 0 ≤ M) :
    ‖y‖ / M + ‖y‖ / M ≤ ‖x - y‖ / M + ‖x - (-y)‖ / M := by
  have h := norm_add_le (y - x) (x - (-y))
  rw [sub_add_sub_cancel, sub_neg_eq_add, ← two_smul ℝ y, norm_smul, Real.norm_two,
    norm_sub_rev y x] at h
  rw [← add_div, ← add_div]
  exact div_le_div_of_nonneg_right (by linarith) hM

theorem exists_hard_history [Nontrivial E] {r : ℕ} {a b t : ℝ}
    (A : Observation r a b E → E) (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, 0 < H.scale ∧ t < normalizedLoss A H := by
  obtain ⟨e, he⟩ := exists_unit_direction (E := E)
  obtain ⟨H, _, hobs, hM, hgap⟩ := indistinguishable_pair e he ht htE
  have htri := two_point_radius_le (A (H.observe r)) H.output hM.le
  by_contra! low
  have h₁ := low H hM
  have h₂ := low H.opposite (H.opposite_scale.symm ▸ hM)
  simp only [normalizedLoss, History.opposite_output, History.opposite_scale, hobs] at h₁ h₂
  linarith

end KVReads.Moments
