module

public import GradientSelection.Centered.AnnularDot
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The annular minimum evaluated in the original finite panel, with a witness
that realizes all individual residual length intervals simultaneously. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix Module Set
open scoped InnerProductSpace

variable {I E H : Type*} [Fintype I] [LinearOrder I]
  [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

theorem totalDot_eq_unreadDot (p q : H) (r : Fin 3 → E) (t c : ℝ) :
    totalDot p q (c+t) (c-t) (gram ℝ r) =
      ⟪p,q⟫_ℝ + unreadDot t c (r 0) (r 1) (r 2) := by
  let U := c • (r 0+r 1)+r 2
  let V := t • (r 0-r 1)
  have hU : update (c+t) (c-t) r = U+V := by
    simp only [update, U, V, add_smul, sub_smul, smul_add, smul_sub]
    abel
  have hV : update (c-t) (c+t) r = U-V := by
    simp only [update, U, V, add_smul, sub_smul, smul_add, smul_sub]
    abel
  rw [totalDot, gramForm_gram, hU, hV]
  have h : ⟪U+V,U-V⟫_ℝ = ‖U‖^2-‖V‖^2 := by
    simp only [inner_add_left, inner_sub_right, real_inner_self_eq_norm_sq, real_inner_comm V U]
    ring
  rw [h, unreadDot]
  simp [U, V, norm_smul, Real.norm_eq_abs, mul_pow]

theorem center_half_coefficients {k N : ℝ} (hk : 0 < k) (hkN : k ≤ N) :
    let t := k⁻¹/2
    let c := t-N⁻¹
    0 < t ∧ |c| ≤ t := by
  let t := k⁻¹/2
  have hN := hk.trans_le hkN
  have hpos : 0 < t := div_pos (inv_pos.mpr hk) (by norm_num)
  have hlo := (inv_pos.mpr hN).le
  have hhi := (inv_le_inv₀ hN hk).mpr hkN
  exact ⟨hpos, abs_le.mpr ⟨by linarith, by linarith⟩⟩

theorem actual_centered_dot_eq_unread (W : Submodule ℝ H) (S F : Finset I) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (z : I → W) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let t := (S.card : ℝ)⁻¹ / 2
    let c := t - (Fintype.card I : ℝ)⁻¹
    let g (i : I) := p i + (z i : H)
    let r := groups (rowGroup S F) (rowScale a b S F) z
    ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ =
      ⟪Conditioned.centered S p, Conditioned.centered F p⟫_ℝ + unreadDot t c (r 0) (r 1) (r 2) := by
  let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
  let b := -(Fintype.card I : ℝ)⁻¹
  let t := (S.card : ℝ)⁻¹ / 2
  let c := t - (Fintype.card I : ℝ)⁻¹
  let r := groups (rowGroup S F) (rowScale a b S F) z
  have ha : a = c+t := by dsimp [a, c, t]; ring
  have hb : b = c-t := by dsimp [b, c, t]; ring
  calc
    _ = totalDot (Conditioned.centered S p) (Conditioned.centered F p) a b
        (gram ℝ r) := (centeredAggregateForms W S F hc p hp z).1.symm
    _ = _ := by
      rw [ha, hb]
      exact totalDot_eq_unreadDot _ _ _ _ _

/-- The paper's clipped annular-dot formula evaluates the minimum of the actual
centered dot, over every panel with independent row-length intervals. -/
theorem actual_annular_dot_minimum (W : Submodule ℝ H) [FiniteDimensional ℝ W]
    (hd : 2 ≤ finrank ℝ W) (S F : Finset I) (hS : S.Nonempty) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (l R : I → ℝ) (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let t := (S.card : ℝ)⁻¹ / 2
    let c := t - (Fintype.card I : ℝ)⁻¹
    let lab := rowGroup S F
    let w := rowScale a b S F
    let u := groupUpper lab w R
    let lo := groupLower lab w l R
    IsLeast {d : ℝ | ∃ z : I → W, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧
      let g (i : I) := p i + (z i : H)
      ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ = d}
      (⟪Conditioned.centered S p, Conditioned.centered F p⟫_ℝ +
        annularDotMinimum t c (u 0) (u 1) (lo 2) (u 2)) := by
  let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
  let b := -(Fintype.card I : ℝ)⁻¹
  let t := (S.card : ℝ)⁻¹ / 2
  let c := t - (Fintype.card I : ℝ)⁻¹
  let lab := rowGroup S F
  let w := rowScale a b S F
  let u := groupUpper lab w R
  let lo := groupLower lab w l R
  have hk : 0 < (S.card : ℝ) := by exact_mod_cast hS.card_pos
  have hkn : (S.card : ℝ) ≤ Fintype.card I := by exact_mod_cast S.card_le_univ
  have ⟨ht,habs⟩ := center_half_coefficients hk hkn
  have hct : c^2 ≤ t^2 := (sq_abs c).symm ▸ pow_le_pow_left₀ (abs_nonneg c) habs 2
  have hLo (j : Fin 3) : 0 ≤ lo j := lowerRadius_nonneg ..
  have hLu (j : Fin 3) : lo j ≤ u j := lowerRadius_le_sum _ _ _
    (fun i ↦ mul_nonneg (abs_nonneg _) (hl i))
    (fun i ↦ mul_le_mul_of_nonneg_left (hu i) (abs_nonneg _))
  obtain ⟨hmem, hmin⟩ := least_unreadDot_annuli (E := W) hd ht hct (hLo 0) (hLo 1)
    (hLu 0) (hLu 1) (hLo 2) (hLu 2)
  dsimp only
  constructor
  · obtain ⟨X, Y, Z, hX, hY, hZ, hval⟩ := hmem
    let v : Fin 3 → W := ![X,Y,Z]
    have hr : radial lo u v := by
      intro j
      fin_cases j
      · exact hX
      · exact hY
      · exact hZ
    obtain ⟨z, hz, he⟩ := (group_realization_iff hd lab w l R hl hu v).mpr hr
    refine ⟨z, hz, ?_⟩
    rw [actual_centered_dot_eq_unread W S F hc p hp z, he]
    exact congrArg (_ + ·) hval
  · rintro d ⟨z, hz, hd'⟩
    have hr := (group_realization_iff hd lab w l R hl hu (groups lab w z)).mp ⟨z, hz, rfl⟩
    have hbnd := hmin ⟨groups lab w z 0, groups lab w z 1, groups lab w z 2, hr 0, hr 1, hr 2, rfl⟩
    rw [← hd', actual_centered_dot_eq_unread W S F hc p hp z]
    exact add_le_add_right hbnd _

end GradientSelection.Centered
