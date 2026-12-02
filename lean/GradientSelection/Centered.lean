module

public import GradientSelection.Centered.Groups

/-! The three-aggregate positive-cosine reduction, with the finite residual rows of each
group realized simultaneously in the prescribed space. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix Module Set
open scoped InnerProductSpace BigOperators

variable {I E H : Type*} [Fintype I] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- In dimension at least two the three-Gram minimum is attained by actual individually
bounded rows. Positivity is required only on admissible rows in the specified space. -/
theorem independentRowsPositiveCosine [FiniteDimensional ℝ E] (hd : 2 ≤ finrank ℝ E)
    (p q : H) {a b : ℝ} (hab : a*b ≤ 0) (label : I → Fin 3) (c l R : I → ℝ)
    (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i)
    (hpos : ∀ z : I → E, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) →
      0 < totalDot p q a b (gram ℝ (groups label c z))) :
    ∃ z : I → E, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧
      (gram ℝ (groups label c z)).rank ≤ 2 ∧
      IsLeast (totalCosine p q a b '' {Q | radialGram (groupLower label c l R) (groupUpper label c R) Q})
        (totalCosine p q a b (gram ℝ (groups label c z))) := by
  let lo := groupLower label c l R
  let hi := groupUpper label c R
  have hL i : 0 ≤ lo i := lowerRadius_nonneg ..
  have hLH i : lo i ≤ hi i := lowerRadius_le_sum _ _ _
    (fun j ↦ mul_nonneg (abs_nonneg _) (hl j)) (fun j ↦ mul_le_mul_of_nonneg_left (hu j) (abs_nonneg _))
  have hU i := (hL i).trans (hLH i)
  have liftPlane (v : Fin 3 → Plane) (hv : radial lo hi v) :
      ∃ z : I → E, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧ gram ℝ (groups label c z) = gram ℝ v := by
    obtain ⟨w, hw⟩ := plane_gram_in_ambient hd v
    have hdiag := (radial_gram_iff lo hi hL hU v).mpr hv
    obtain ⟨z, hz, he⟩ := (group_realization_iff hd label c l R hl hu w).mpr
      ((radial_gram_iff lo hi hL hU w).mp (hw ▸ hdiag))
    exact ⟨z, hz, he ▸ hw⟩
  have hplane (v : Fin 3 → Plane) (hv : radial lo hi v) : 0 < totalDot p q a b (gram ℝ v) := by
    obtain ⟨z, hz, he⟩ := liftPlane v hv
    exact he ▸ hpos z hz
  obtain ⟨v, hv, hmin⟩ := positiveCosinePlanarOptimum p q hab lo hi hL hLH hplane
  obtain ⟨z, hz, he⟩ := liftPlane v hv
  refine ⟨z, hz, ?_, he ▸ hmin⟩
  rw [he]
  simpa using Conditioned.gram_rank_le v

/-- Centering is additive and commutes with the unread-space inclusion. -/
theorem centered_split (W : Submodule ℝ H) (A : Finset I) (p : I → H) (z : I → W) :
    Conditioned.centered A (fun i ↦ p i + (z i : H)) =
      Conditioned.centered A p + ((Conditioned.centered A z : W) : H) := by
  simp [Conditioned.centered, Finset.sum_add_distrib, smul_add]
  abel

/-- Centering rows in the orthogonal read space keeps the visible update in that space. -/
theorem centered_orthogonal (W : Submodule ℝ H) (A : Finset I) (p : I → H)
    (hp : ∀ i, p i ∈ Wᗮ) : Conditioned.centered A p ∈ Wᗮ :=
  Wᗮ.sub_mem (Wᗮ.smul_mem _ (Wᗮ.sum_mem fun i _ ↦ hp i))
    (Wᗮ.smul_mem _ (Wᗮ.sum_mem fun i _ ↦ hp i))

variable [LinearOrder I]

/-- For the manuscript's exchange, common, and outside groups, both the dot and cosine
computed from the three-row Gram are the dot and cosine of the actual centered gradients. -/
theorem centeredAggregateForms (W : Submodule ℝ H) (S F : Finset I) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (z : I → W) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let Q := gram ℝ (groups (rowGroup S F) (rowScale a b S F) z)
    let g (i : I) := p i + (z i : H)
    totalDot (Conditioned.centered S p) (Conditioned.centered F p) a b Q =
        ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ ∧
      totalCosine (Conditioned.centered S p) (Conditioned.centered F p) a b Q =
        Pairwise.normalizedDot (Conditioned.centered S g) (Conditioned.centered F g) := by
  dsimp only
  obtain ⟨hS, hF⟩ := centered_updates_eq_groups S F hc z
  simp only [centered_split W, hS, hF]
  have hps := centered_orthogonal W S p hp
  have hpf := centered_orthogonal W F p hp
  refine ⟨?_, totalCosine_eq_actual W _ _ hps hpf _ _ _⟩
  have hs0 (v : W) : ⟪Conditioned.centered S p, (v : H)⟫_ℝ = 0 :=
    Submodule.inner_left_of_mem_orthogonal v.property hps
  have hf0 (v : W) : ⟪(v : H), Conditioned.centered F p⟫_ℝ = 0 :=
    Submodule.inner_right_of_mem_orthogonal v.property hpf
  simp only [totalDot, gramForm_gram, inner_add_left, inner_add_right, hs0, hf0, add_zero, zero_add]
  rfl

/-- Appendix B's rank-two reduction in the original finite-row model. The two selected
sets have equal positive cardinality and every residual row is chosen from its own annulus. -/
theorem actualCenteredCosineMinimum (W : Submodule ℝ H) [FiniteDimensional ℝ W]
    (hd : 2 ≤ finrank ℝ W) (S F : Finset I) (hs : S.Nonempty) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (l R : I → ℝ) (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i)
    (hpos : ∀ z : I → W, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) →
      let g (i : I) := p i + (z i : H)
      0 < ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let lab := rowGroup S F
    let c := rowScale a b S F
    ∃ z : I → W, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧ (gram ℝ (groups lab c z)).rank ≤ 2 ∧
      let g (i : I) := p i + (z i : H)
      IsLeast (totalCosine (Conditioned.centered S p) (Conditioned.centered F p) a b ''
        {Q | radialGram (groupLower lab c l R) (groupUpper lab c R) Q})
        (Pairwise.normalizedDot (Conditioned.centered S g) (Conditioned.centered F g)) := by
  let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
  let b := -(Fintype.card I : ℝ)⁻¹
  have hk : 0 < (S.card : ℝ) := by exact_mod_cast hs.card_pos
  have hkn : (S.card : ℝ) ≤ Fintype.card I := by exact_mod_cast S.card_le_univ
  have ha : 0 ≤ a := sub_nonneg.mpr ((inv_le_inv₀ (hk.trans_le hkn) hk).mpr hkn)
  have hb : b ≤ 0 := neg_nonpos.mpr (inv_nonneg.mpr (hk.trans_le hkn).le)
  obtain ⟨z, hz, hr, hmin⟩ := independentRowsPositiveCosine hd
    (Conditioned.centered S p) (Conditioned.centered F p) (mul_nonpos_of_nonneg_of_nonpos ha hb)
    (rowGroup S F) (rowScale a b S F) l R hl hu
    (fun z hz ↦ ((centeredAggregateForms W S F hc p hp z).1.symm ▸ hpos z hz))
  refine ⟨z, hz, hr, ?_⟩
  dsimp only
  rw [← (centeredAggregateForms W S F hc p hp z).2]
  exact hmin

end GradientSelection.Centered
