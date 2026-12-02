module

public import GradientSelection.Centered.RadialMinimum
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Normed.Module.RCLike.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The annular centered dot can always be improved by extending the exchange
aggregates to their outer spheres. -/

@[expose] public section

namespace GradientSelection.Centered

open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

noncomputable def unreadDot (t c : ℝ) (X Y Z : E) : ℝ :=
  ‖c • (X+Y)+Z‖^2 - t^2*‖X-Y‖^2

theorem unreadDot_swap (t c : ℝ) (X Y Z : E) : unreadDot t c X Y Z = unreadDot t c Y X Z := by
  unfold unreadDot
  rw [add_comm X Y, norm_sub_rev]

private theorem exists_radial_direction (e₀ X : E) (he₀ : ‖e₀‖ = 1) :
    ∃ e : E, ‖e‖ = 1 ∧ X = ‖X‖ • e := by
  by_cases h : X = 0
  · exact ⟨e₀, he₀, by simp [h]⟩
  · refine ⟨‖X‖⁻¹ • X, norm_smul_inv_norm (𝕜 := ℝ) h, ?_⟩
    rw [smul_smul, mul_inv_cancel₀ (norm_ne_zero_iff.mpr h), one_smul]

/-- Fixing the other two rows, some point on the exchange sphere has no larger dot
than the given point in the ball. This also works in a one-dimensional unread space. -/
theorem unreadDot_outer_exchange {t c R : ℝ} (hct : c^2 ≤ t^2)
    (e₀ X Y Z : E) (he₀ : ‖e₀‖ = 1) (hX : ‖X‖ ≤ R) :
    ∃ X' : E, ‖X'‖ = R ∧ unreadDot t c X' Y Z ≤ unreadDot t c X Y Z := by
  have hR := (norm_nonneg X).trans hX
  obtain ⟨e, he, hd⟩ := exists_radial_direction e₀ X he₀
  let D := c • Y + Z
  let a := c^2-t^2
  let b := 2*c*⟪e,D⟫_ℝ + 2*t^2*⟪e,Y⟫_ℝ
  let d := ‖D‖^2-t^2*‖Y‖^2
  have hexpand (s : ℝ) : unreadDot t c (s • e) Y Z = a*s^2+b*s+d := by
    unfold unreadDot
    have hsum : c • (s • e + Y) + Z = (c*s) • e + D := by
      simp [D, smul_add, smul_smul, add_assoc]
    rw [hsum, norm_add_sq_real, norm_sub_sq_real]
    simp only [norm_smul, Real.norm_eq_abs, he, mul_one, sq_abs, real_inner_smul_left]
    dsimp [a, b, d]
    ring
  let r := if 0 ≤ b then -R else R
  have hra : |r| = R := by
    by_cases hb : 0 ≤ b <;> simp [r, hb, abs_of_nonneg hR]
  have hl : b*r ≤ b*‖X‖ := by
    by_cases hb : 0 ≤ b
    · have hs : -R ≤ ‖X‖ := (neg_nonpos.mpr hR).trans (norm_nonneg _)
      simpa [r, hb] using mul_le_mul_of_nonneg_left hs hb
    · simpa [r, hb] using mul_le_mul_of_nonpos_left hX (le_of_not_ge hb)
  have hq : a*r^2 ≤ a*‖X‖^2 := by
    have hr : r^2 = R^2 := by rw [← sq_abs r, hra]
    rw [hr]
    exact mul_le_mul_of_nonpos_left (pow_le_pow_left₀ (norm_nonneg _) hX 2) (sub_nonpos.mpr hct)
  refine ⟨r • e, by simp [norm_smul, Real.norm_eq_abs, he, hra], ?_⟩
  calc
    unreadDot t c (r • e) Y Z = a*r^2+b*r+d := hexpand r
    _ ≤ a*‖X‖^2+b*‖X‖+d := by linarith
    _ = unreadDot t c (‖X‖ • e) Y Z := (hexpand _).symm
    _ = unreadDot t c X Y Z := by rw [← hd]

/-- Both exchange lengths can be set to their upper caps in one minimizing direction. -/
theorem unreadDot_outer_exchanges {t c x y : ℝ} (hct : c^2 ≤ t^2)
    (e X Y Z : E) (he : ‖e‖ = 1) (hX : ‖X‖ ≤ x) (hY : ‖Y‖ ≤ y) :
    ∃ X' Y' : E, ‖X'‖ = x ∧ ‖Y'‖ = y ∧ unreadDot t c X' Y' Z ≤ unreadDot t c X Y Z := by
  obtain ⟨X', hX', hx⟩ := unreadDot_outer_exchange hct e X Y Z he hX
  obtain ⟨Y', hY', hy⟩ := unreadDot_outer_exchange hct e Y X' Z he hY
  rw [unreadDot_swap t c Y' X', unreadDot_swap t c Y X'] at hy
  exact ⟨X', Y', hX', hY', hy.trans hx⟩

end GradientSelection.Centered
