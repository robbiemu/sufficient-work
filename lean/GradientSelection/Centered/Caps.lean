module

public import GradientSelection.Centered.AnnularPanel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The sharp centered-dot formula for caps, including a one-dimensional unread space. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Set
open scoped BigOperators InnerProductSpace

def capDeficit (c x y W : ℝ) : ℝ := max 0 (|c| * |x-y| - W)

private theorem capDeficit_lower {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {W : ℝ} (c : ℝ) (X Y Z : E) (hZ : ‖Z‖ ≤ W) :
    capDeficit c ‖X‖ ‖Y‖ W ≤ ‖c • (X+Y)+Z‖ := by
  have hxy : |‖X‖-‖Y‖| ≤ ‖X+Y‖ := by
    simpa [norm_neg, sub_neg_eq_add] using abs_norm_sub_norm_le X (-Y)
  have hle := mul_le_mul_of_nonneg_left hxy (abs_nonneg c)
  have hr := norm_add_le (c • (X+Y)+Z) (-Z)
  rw [add_neg_cancel_right, norm_neg, norm_smul, Real.norm_eq_abs] at hr
  exact max_le (norm_nonneg _) (by linarith)

private theorem signed_interval_gap {W z : ℝ} (hW : 0 ≤ W) :
    radiusGap (-W) W z = max 0 (|z|-W) := by
  unfold radiusGap
  by_cases hz : 0 ≤ z
  · rw [max_eq_right (show -W-z ≤ max 0 (z-W) by
      exact (by linarith : -W-z ≤ 0).trans (le_max_left _ _)), abs_of_nonneg hz]
  · have hz' := le_of_not_ge hz
    rw [max_eq_left (show z-W ≤ 0 by linarith), max_comm, abs_of_nonpos hz']
    congr 1
    ring

/-- The exact dot on three capped aggregate balls. An antiparallel witness exists
along any supplied unit direction, so no planar dimension bound is needed. -/
theorem least_unreadDot_caps {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (e : E) (he : ‖e‖ = 1) {t c x y W : ℝ} (hct : c^2 ≤ t^2)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hW : 0 ≤ W) :
    IsLeast {v : ℝ | ∃ X Y Z : E, ‖X‖ ≤ x ∧ ‖Y‖ ≤ y ∧ ‖Z‖ ≤ W ∧ unreadDot t c X Y Z = v}
      (capDeficit c x y W ^ 2 - t^2 * (x+y)^2) := by
  constructor
  · let α := c*(x-y)
    let z := clipRadius (-W) W α
    have hz : z ∈ Icc (-W) W := clipRadius_mem (by linarith) α
    have hza : |z| ≤ W := abs_le.mpr hz
    refine ⟨x • e, (-y) • e, (-z) • e, ?_, ?_, ?_, ?_⟩
    · simp [norm_smul, Real.norm_eq_abs, he, abs_of_nonneg hx]
    · simp [norm_smul, Real.norm_eq_abs, he, abs_of_nonneg hy]
    · simpa [norm_smul, Real.norm_eq_abs, he] using hza
    have hs : c • (x • e + (-y) • e)+(-z) • e = (α-z) • e := by
      rw [← add_smul, smul_smul, ← add_smul]
      congr 1
    have hd : x • e - (-y) • e = (x+y) • e := by rw [← sub_smul]; congr 1; ring
    unfold unreadDot
    rw [hs, hd, norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, he, mul_one, mul_one,
      radiusGap_at_clip (show -W ≤ W by linarith) α, signed_interval_gap hW]
    simp [capDeficit, α, abs_mul, abs_of_nonneg (add_nonneg hx hy)]
  · rintro v ⟨X,Y,Z,hX,hY,hZ,rfl⟩
    obtain ⟨X',Y',h₁,h₂,hb⟩ := unreadDot_outer_exchanges hct e X Y Z he hX hY
    refine le_trans ?_ hb
    have hlow := capDeficit_lower c X' Y' Z hZ
    rw [h₁,h₂] at hlow
    have hnorm := norm_sub_le X' Y'
    rw [h₁,h₂] at hnorm
    have h₁' := pow_le_pow_left₀ (show 0 ≤ capDeficit c x y W from le_max_left _ _) hlow 2
    have h₂' := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hnorm 2) (sq_nonneg t)
    unfold unreadDot
    linarith

/-- Each group of weighted capped rows fills its entire ball in any unread space.
A common direction for the rows realizes a prescribed aggregate. -/
theorem group_caps_realization_iff {I E : Type*} [Fintype I] [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (lab : I → Fin 3) (w R : I → ℝ) (hR : ∀ i, 0 ≤ R i)
    (v : Fin 3 → E) :
    (∃ z : I → E, (∀ i, ‖z i‖ ≤ R i) ∧ groups lab w z = v) ↔
      ∀ j, ‖v j‖ ≤ groupUpper lab w R j := by
  classical
  constructor
  · rintro ⟨z,hz,rfl⟩ j
    apply (norm_sum_le ..).trans
    apply Finset.sum_le_sum
    intro i _
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left (hz i) (abs_nonneg _)
  · intro hv
    let u := groupUpper lab w R
    have hu (j : Fin 3) : 0 ≤ u j := (norm_nonneg _).trans (hv j)
    let s (i : I) : ℝ := if 0 ≤ w i then 1 else -1
    have hs (i : I) : w i*s i = |w i| := by
      by_cases h : 0 ≤ w i
      · simp [s,h,abs_of_nonneg h]
      · simp [s,h,abs_of_nonpos (le_of_not_ge h)]
    have hsa (i : I) : |s i| = 1 := by
      unfold s
      split <;> norm_num
    let z (i : I) : E := (s i*(R i/u (lab i))) • v (lab i)
    refine ⟨z, ?_, ?_⟩
    · intro i
      have h₀ : 0 ≤ R i/u (lab i) := div_nonneg (hR i) (hu _)
      rw [show ‖z i‖ = (R i/u (lab i))* ‖v (lab i)‖ by
        simp only [z,norm_smul,Real.norm_eq_abs,abs_mul,hsa,abs_of_nonneg h₀,one_mul]]
      by_cases hn : u (lab i) = 0
      · simp [hn,hR i]
      · have hpos := lt_of_le_of_ne (hu (lab i)) (Ne.symm hn)
        calc
          _ ≤ (R i/u (lab i)) * u (lab i) := mul_le_mul_of_nonneg_left (hv _) h₀
          _ = _ := div_mul_cancel₀ _ hpos.ne'
    · ext j
      simp only [groups]
      have he : ∑ i ∈ members lab j, w i • z i =
          ∑ i ∈ members lab j, (|w i| * R i/u j) • v j := by
        apply Finset.sum_congr rfl
        intro i hi
        have hj := (Finset.mem_filter.mp hi).2
        simp [z,hj,smul_smul, ← mul_assoc, hs, mul_div_assoc]
      rw [he, ← Finset.sum_smul, ← Finset.sum_div]
      change (u j/u j) • v j = _
      by_cases hj : u j = 0
      · have hz : v j = 0 := norm_le_zero_iff.mp (hj ▸ hv j)
        simp [hz]
      · simp [hj]

/-- The independent-cap minimum for the original finite row panel. The unit
direction is the sole dimension requirement. -/
theorem actual_cap_dot_minimum {I H : Type*} [Fintype I] [LinearOrder I]
    [NormedAddCommGroup H] [InnerProductSpace ℝ H] (W : Submodule ℝ H)
    (e : W) (he : ‖e‖ = 1) (S F : Finset I) (hS : S.Nonempty) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (R : I → ℝ) (hR : ∀ i, 0 ≤ R i) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let t := (S.card : ℝ)⁻¹ / 2
    let c := t - (Fintype.card I : ℝ)⁻¹
    let u := groupUpper (rowGroup S F) (rowScale a b S F) R
    IsLeast {d : ℝ | ∃ z : I → W, (∀ i, ‖z i‖ ≤ R i) ∧
      let g (i : I) := p i + (z i : H)
      ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ = d}
      (⟪Conditioned.centered S p, Conditioned.centered F p⟫_ℝ +
        (capDeficit c (u 0) (u 1) (u 2)^2 - t^2*(u 0+u 1)^2)) := by
  let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
  let b := -(Fintype.card I : ℝ)⁻¹
  let t := (S.card : ℝ)⁻¹ / 2
  let c := t - (Fintype.card I : ℝ)⁻¹
  let lab := rowGroup S F
  let w := rowScale a b S F
  let u := groupUpper lab w R
  have hk : 0 < (S.card : ℝ) := by exact_mod_cast hS.card_pos
  have hkn : (S.card : ℝ) ≤ Fintype.card I := by exact_mod_cast S.card_le_univ
  have habs : |c| ≤ t := (center_half_coefficients hk hkn).2
  have hct : c^2 ≤ t^2 := (sq_abs c).symm ▸ pow_le_pow_left₀ (abs_nonneg c) habs 2
  have hu (j : Fin 3) : 0 ≤ u j :=
    Finset.sum_nonneg fun i _ ↦ mul_nonneg (abs_nonneg _) (hR i)
  obtain ⟨hm,hmin⟩ := least_unreadDot_caps e he hct (hu 0) (hu 1) (hu 2)
  dsimp only
  constructor
  · obtain ⟨X,Y,Z,hX,hY,hZ,hv⟩ := hm
    let v : Fin 3 → W := ![X,Y,Z]
    have hr (j : Fin 3) : ‖v j‖ ≤ u j := by
      fin_cases j
      · exact hX
      · exact hY
      · exact hZ
    obtain ⟨z,hz,heq⟩ := (group_caps_realization_iff lab w R hR v).mpr hr
    refine ⟨z,hz,?_⟩
    rw [actual_centered_dot_eq_unread W S F hc p hp z, heq]
    exact congrArg (_ + ·) hv
  · rintro d ⟨z,hz,hd⟩
    have hr := (group_caps_realization_iff lab w R hR (groups lab w z)).mp ⟨z,hz,rfl⟩
    have hb := hmin ⟨groups lab w z 0, groups lab w z 1, groups lab w z 2, hr 0, hr 1, hr 2, rfl⟩
    rw [← hd, actual_centered_dot_eq_unread W S F hc p hp z]
    exact add_le_add_right hb _

end GradientSelection.Centered
