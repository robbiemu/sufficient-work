module

public import Mathlib.Topology.ContinuousMap.Compact
public import Mathlib.Tactic

/-! A small perturbation in the right direction at every extremum reduces the uniform error. -/

@[expose] public section

namespace KVReads.Moments

private theorem uniform_margin {X : Type*} [TopologicalSpace X] [CompactSpace X]
    (f g : C(X, ℝ)) (hδ : 0 < ‖f‖)
    (hpos : ∀ x, f x = ‖f‖ → 0 < g x) (hneg : ∀ x, f x = -‖f‖ → g x < 0) :
    ∃ m : ℝ, 0 < m ∧ m ≤ ‖f‖ ∧ ∀ x, f x * g x ≤ 0 → |f x| ≤ ‖f‖ - m := by
  let bad : Set X := {x | f x * g x ≤ 0}
  have hc : IsClosed bad := isClosed_le (by fun_prop) continuous_const
  by_cases hn : bad.Nonempty
  · obtain ⟨x, hx, hmax⟩ := hc.isCompact.exists_isMaxOn hn
      (f := fun x ↦ |f x|) (by fun_prop)
    have hbound : |f x| ≤ ‖f‖ := by
      simpa only [Real.norm_eq_abs] using f.norm_coe_le_norm x
    have hin : f x * g x ≤ 0 := hx
    have hlt : |f x| < ‖f‖ := by
      apply lt_of_le_of_ne hbound
      intro heq
      rcases (abs_eq hδ.le).1 heq with hp | hm
      · exact hin.not_gt (mul_pos (hp ▸ hδ) (hpos x hp))
      · have hfx : f x < 0 := by linarith
        exact hin.not_gt (mul_pos_of_neg_of_neg hfx (hneg x hm))
    refine ⟨‖f‖ - |f x|, sub_pos.mpr hlt, sub_le_self _ (abs_nonneg _), fun y hy ↦ ?_⟩
    rw [sub_sub_cancel]
    exact hmax (show y ∈ bad from hy)
  · exact ⟨‖f‖, hδ, le_rfl, fun y hy ↦ (hn ⟨y, hy⟩).elim⟩

/-- A continuous direction with the residual's sign at every maximum of its absolute value
strictly improves that residual for some positive step size. -/
theorem exists_smaller_residual {X : Type*} [TopologicalSpace X] [CompactSpace X]
    (f g : C(X, ℝ)) (hδ : 0 < ‖f‖)
    (hpos : ∀ x, f x = ‖f‖ → 0 < g x) (hneg : ∀ x, f x = -‖f‖ → g x < 0) :
    ∃ ε : ℝ, 0 < ε ∧ ‖f - ε • g‖ < ‖f‖ := by
  obtain ⟨m, hm, hmδ, hmargin⟩ := uniform_margin f g hδ hpos hneg
  have hden : 0 < ‖g‖ + 1 := by positivity
  let ε := m / (‖g‖ + 1)
  have hε : 0 < ε := div_pos hm hden
  have hstep : ε * ‖g‖ < m := by
    have h := div_mul_cancel₀ m hden.ne'
    change ε * (‖g‖ + 1) = m at h
    linarith
  refine ⟨ε, hε, ((f - ε • g).norm_lt_iff hδ).2 fun x ↦ ?_⟩
  change ‖f x - ε * g x‖ < ‖f‖
  rw [Real.norm_eq_abs]
  have hfx : |f x| ≤ ‖f‖ := by simpa only [Real.norm_eq_abs] using f.norm_coe_le_norm x
  have hgx : ε * |g x| < m := by
    have hle : |g x| ≤ ‖g‖ := by simpa only [Real.norm_eq_abs] using g.norm_coe_le_norm x
    exact (mul_le_mul_of_nonneg_left hle hε.le).trans_lt hstep
  by_cases h : f x * g x ≤ 0
  · calc
      _ ≤ |f x| + |ε * g x| := abs_sub _ _
      _ = |f x| + ε * |g x| := by rw [abs_mul, abs_of_pos hε]
      _ < ‖f‖ := by linarith [hmargin x h]
  · obtain ⟨hlo, hhi⟩ := abs_le.mp hfx
    rcases mul_pos_iff.mp (lt_of_not_ge h) with ⟨hp, hgp⟩ | ⟨hn, hgn⟩
    · rw [abs_of_pos hgp] at hgx
      have hεg := mul_pos hε hgp
      exact abs_lt.mpr ⟨by linarith, by linarith⟩
    · rw [abs_of_neg hgn, mul_neg] at hgx
      have hεg := mul_neg_of_pos_of_neg hε hgn
      exact abs_lt.mpr ⟨by linarith, by linarith⟩

end KVReads.Moments
