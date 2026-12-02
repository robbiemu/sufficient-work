module

public import GradientSelection.Centered.Caps
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The sharp dot lower bound and the uniform half-difference cap imply the
positive centered-cosine certificate. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open scoped InnerProductSpace

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- A positive dot lower bound and an upper bound on the squared half-difference
give a uniform lower bound on the cosine. -/
theorem cosine_bound_of_dot_and_halfDiff {x y : H} {d B : ℝ} (hd : 0 < d)
    (hdot : d ≤ ⟪x,y⟫_ℝ) (hB : ‖(1/2 : ℝ) • (x-y)‖^2 ≤ B) :
    d/(d+2*B) ≤ Pairwise.normalizedDot x y := by
  have hB0 : 0 ≤ B := (sq_nonneg _).trans hB
  have hden : 0 < d+2*B := by linarith
  have hx : x ≠ 0 := by
    intro hx
    simp [hx] at hdot
    linarith
  have hy : y ≠ 0 := by
    intro hy
    simp [hy] at hdot
    linarith
  have hn : 0 < ‖x‖*‖y‖ := mul_pos (norm_pos_iff.mpr hx) (norm_pos_iff.mpr hy)
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by norm_num : 0 ≤ (1/2 : ℝ)), mul_pow,
    norm_sub_sq_real] at hB
  have hamb : ‖x‖*‖y‖ ≤ ⟪x,y⟫_ℝ+2*B := by
    nlinarith only [hB, sq_nonneg (‖x‖-‖y‖)]
  unfold Pairwise.normalizedDot
  apply (div_le_div_iff₀ hden hn).mpr
  have hu := mul_le_mul_of_nonneg_left hamb hd.le
  have hv := mul_le_mul_of_nonneg_right hdot (show 0 ≤ 2*B by positivity)
  nlinarith only [hu,hv]

variable {I : Type*} [Fintype I] [LinearOrder I]

private theorem center_halfDiff_bound (W : Submodule ℝ H)
    (S F : Finset I) (hc : F.card = S.card) (p : I → H)
    (hp : ∀ i, p i ∈ Wᗮ) (R : I → ℝ) (hR : ∀ i, 0 ≤ R i)
    (z : I → W) (hz : ∀ i, ‖z i‖ ≤ R i) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let t := (S.card : ℝ)⁻¹/2
    let u := groupUpper (rowGroup S F) (rowScale a b S F) R
    let g (i : I) := p i + (z i : H)
    ‖(1/2 : ℝ) • (Conditioned.centered S g - Conditioned.centered F g)‖^2 ≤
      ‖(1/2 : ℝ) • (Conditioned.centered S p - Conditioned.centered F p)‖^2 +
        t^2*(u 0+u 1)^2 := by
  let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
  let b := -(Fintype.card I : ℝ)⁻¹
  let t := (S.card : ℝ)⁻¹/2
  let lab := rowGroup S F
  let w := rowScale a b S F
  let u := groupUpper lab w R
  let r := groups lab w z
  let vis := (1/2 : ℝ) • (Conditioned.centered S p - Conditioned.centered F p)
  let body := t • (r 0-r 1)
  have hvis : vis ∈ Wᗮ := Wᗮ.smul_mem _ (Wᗮ.sub_mem
    (centered_orthogonal W S p hp) (centered_orthogonal W F p hp))
  have hort : ⟪vis, (body : H)⟫_ℝ = 0 :=
    Submodule.inner_left_of_mem_orthogonal body.property hvis
  obtain ⟨hS,hF⟩ := centered_updates_eq_groups S F hc z
  change Conditioned.centered S z = update a b r at hS
  change Conditioned.centered F z = update b a r at hF
  have hrl : (1/2 : ℝ) • (update a b r - update b a r) = body := by
    have he : update a b r - update b a r = (a-b) • (r 0-r 1) := by
      simp only [update, sub_smul, smul_sub]
      abel
    have hc' : (1/2 : ℝ)*(a-b) = t := by dsimp [a,b,t]; ring
    rw [he, smul_smul, hc']
  have hsplit :
      (1/2 : ℝ) • (Conditioned.centered S (fun i ↦ p i + (z i : H)) -
        Conditioned.centered F (fun i ↦ p i + (z i : H))) = vis + (body : H) := by
    rw [centered_split W S p z, centered_split W F p z, hS, hF, ← hrl]
    simp only [vis, Submodule.coe_smul_of_tower, Submodule.coe_sub, smul_sub, smul_add]
    abel
  have hr := (group_caps_realization_iff lab w R hR r).mp ⟨z,hz,rfl⟩
  have hbound := (norm_sub_le (r 0) (r 1)).trans (add_le_add (hr 0) (hr 1))
  have hsq := pow_le_pow_left₀ (norm_nonneg _) hbound 2
  dsimp only
  rw [hsplit, norm_add_sq_real, hort]
  change ‖vis‖^2+2*0+‖body‖^2 ≤ ‖vis‖^2+t^2*(u 0+u 1)^2
  simp only [body, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, mul_zero, add_zero]
  exact add_le_add_right (mul_le_mul_of_nonneg_left hsq (sq_nonneg t)) _

/-- The independent-cap cosine certificate uses the exact dot floor and the full
half-difference cap. Their sum in the denominator is the paper's A_* + B_*. -/
theorem actual_cap_cosine_bound (W : Submodule ℝ H) (e : W) (he : ‖e‖ = 1)
    (S F : Finset I) (hS : S.Nonempty) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (R : I → ℝ) (hR : ∀ i, 0 ≤ R i) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let t := (S.card : ℝ)⁻¹/2
    let c := t-(Fintype.card I : ℝ)⁻¹
    let u := groupUpper (rowGroup S F) (rowScale a b S F) R
    let d := ⟪Conditioned.centered S p, Conditioned.centered F p⟫_ℝ +
      (capDeficit c (u 0) (u 1) (u 2)^2-t^2*(u 0+u 1)^2)
    let B := ‖(1/2 : ℝ) • (Conditioned.centered S p - Conditioned.centered F p)‖^2 +
      t^2*(u 0+u 1)^2
    0 < d → ∀ z : I → W, (∀ i, ‖z i‖ ≤ R i) →
      let g (i : I) := p i + (z i : H)
      d/(d+2*B) ≤ Pairwise.normalizedDot (Conditioned.centered S g) (Conditioned.centered F g) := by
  intro a b t c u d B hd z hz g
  have hd' := (actual_cap_dot_minimum W e he S F hS hc p hp R hR).2 ⟨z,hz,rfl⟩
  exact cosine_bound_of_dot_and_halfDiff hd hd' (center_halfDiff_bound W S F hc p hp R hR z hz)

end GradientSelection.Centered
