module

public import GradientSelection.Centered
public import GradientSelection.Conditioned.Perspective

/-! The reciprocal perspective program for the three aggregate Gram rows, with
both endpoints of every diagonal interval carried through homogenization. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix Module Set
open scoped InnerProductSpace Matrix

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

abbrev AggregateGram := Matrix (Fin 3) (Fin 3) ℝ

def liftedAggregateForm (fixed a b c d scale : ℝ) (X : AggregateGram) : ℝ :=
  scale * fixed + gramForm a b c d X

private theorem liftedAggregateForm_scale (fixed a b c d scale : ℝ) (Q : AggregateGram) :
    liftedAggregateForm fixed a b c d scale (scale • Q) =
      scale * (fixed + gramForm a b c d Q) := by
  simp [liftedAggregateForm, gramForm, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, mul_add]

def liftedRadialGram (lo hi : Fin 3 → ℝ) (scale : ℝ) (X : AggregateGram) : Prop :=
  0 ≤ scale ∧ X.PosSemidef ∧ ∀ i, X i i ∈ Icc (scale * lo i ^ 2) (scale * hi i ^ 2)

theorem liftedRadialGram_scale (lo hi : Fin 3 → ℝ) {scale : ℝ} (hs : 0 < scale) (Q : AggregateGram) :
    liftedRadialGram lo hi scale (scale • Q) ↔ radialGram lo hi Q := by
  simp only [liftedRadialGram, radialGram, hs.le, true_and, Conditioned.posSemidef_smul_iff_of_pos hs,
    mem_Icc, Matrix.smul_apply, smul_eq_mul, mul_le_mul_iff_of_pos_left hs]

/-- Feasible objective values of the normalized three-by-three perspective SDP. -/
def annularPerspectiveValues (p q : H) (a b : ℝ) (lo hi : Fin 3 → ℝ) : Set ℝ :=
  {u | 0 ≤ u ∧ ∃ (scale : ℝ) (X : AggregateGram), liftedRadialGram lo hi scale X ∧
    liftedAggregateForm ⟪p,q⟫_ℝ a b b a scale X = 1 ∧
    (!![liftedAggregateForm (‖p‖^2) a b a b scale X, u;
        u, liftedAggregateForm (‖q‖^2) b a b a scale X] : Matrix (Fin 2) (Fin 2) ℝ).PosSemidef}

private theorem aggregate_scale_pos {lo hi : Fin 3 → ℝ} {scale : ℝ} {X : AggregateGram}
    (hX : liftedRadialGram lo hi scale X) {v a b : ℝ}
    (hn : liftedAggregateForm v a b b a scale X = 1) : 0 < scale := by
  by_contra! h
  have hs := le_antisymm h hX.1
  have hz := Conditioned.eq_zero_of_posSemidef_diag_nonpos X hX.2.1
    (fun i ↦ by simpa [hs] using (hX.2.2 i).2)
  simp [hs, hz, liftedAggregateForm, gramForm] at hn

private theorem aggregate_norms_pos (p q : H) (a b : ℝ) {Q : AggregateGram} (hQ : Q.PosSemidef)
    (hC : 0 < totalDot p q a b Q) : 0 < totalNormSq p a b Q ∧ 0 < totalNormSq q b a Q := by
  obtain ⟨r,rfl⟩ := (Conditioned.exists_gram_iff (W := EuclideanSpace ℝ (Fin 3)) Q).mpr
    ⟨hQ, by simpa using Q.rank_le_card_width⟩
  exact normSq_pos_of_dot_pos p q a b r hC

private theorem aggregate_block_iff (p q : H) (a b : ℝ) {Q : AggregateGram} (hQ : Q.PosSemidef)
    {scale u : ℝ} (hs : 0 < scale) (hu : 0 ≤ u) (hn : scale * totalDot p q a b Q = 1) :
    (!![liftedAggregateForm (‖p‖^2) a b a b scale (scale • Q), u;
        u, liftedAggregateForm (‖q‖^2) b a b a scale (scale • Q)] :
      Matrix (Fin 2) (Fin 2) ℝ).PosSemidef ↔ u ≤ (totalCosine p q a b Q)⁻¹ := by
  have hC : 0 < totalDot p q a b Q := (mul_pos_iff_of_pos_left hs).mp (hn ▸ zero_lt_one)
  obtain ⟨hA,hB⟩ := aggregate_norms_pos p q a b hQ hC
  have hscale : scale = (totalDot p q a b Q)⁻¹ := by
    rw [← one_div]
    exact (eq_div_iff hC.ne').mpr hn
  simp only [liftedAggregateForm_scale]
  change (!![scale * totalNormSq p a b Q,u;u,scale * totalNormSq q b a Q] :
    Matrix (Fin 2) (Fin 2) ℝ).PosSemidef ↔ _
  rw [Conditioned.perspective_block_scaled hs hA hB hu, Real.sqrt_mul hA.le, totalCosine,
    inv_div, hscale, mul_comm, ← div_eq_mul_inv]

/-- Normalizing and recovering the Gram preserves both diagonal endpoints. The
objective ranges up to the reciprocal signed cosine on each positive-dot Gram. -/
theorem annularPerspectiveValues_iff (p q : H) (a b : ℝ) (lo hi : Fin 3 → ℝ) (u : ℝ) :
    u ∈ annularPerspectiveValues p q a b lo hi ↔
      0 ≤ u ∧ ∃ Q, radialGram lo hi Q ∧ 0 < totalDot p q a b Q ∧
        u ≤ (totalCosine p q a b Q)⁻¹ := by
  constructor
  · rintro ⟨hu,scale,X,hX,hn,hB⟩
    have hs := aggregate_scale_pos hX hn
    let Q := scale⁻¹ • X
    have he : scale • Q = X := by simp [Q, smul_smul, mul_inv_cancel₀ hs.ne']
    rw [← he] at hX hn hB
    have hQ := (liftedRadialGram_scale lo hi hs Q).mp hX
    rw [liftedAggregateForm_scale, ← totalDot] at hn
    exact ⟨hu,Q,hQ,(mul_pos_iff_of_pos_left hs).mp (hn ▸ zero_lt_one),
      (aggregate_block_iff p q a b hQ.1 hs hu hn).mp hB⟩
  · rintro ⟨hu,Q,hQ,hC,hU⟩
    let scale := (totalDot p q a b Q)⁻¹
    have hs : 0 < scale := inv_pos.mpr hC
    have hn : scale * totalDot p q a b Q = 1 := inv_mul_cancel₀ hC.ne'
    refine ⟨hu,scale,scale • Q,(liftedRadialGram_scale lo hi hs Q).mpr hQ,?_,
      (aggregate_block_iff p q a b hQ.1 hs hu hn).mpr hU⟩
    rwa [liftedAggregateForm_scale, ← totalDot]

variable {I : Type*} [Fintype I] [LinearOrder I]

/-- The original centered row-cosine minimum is attained in residual dimension
at least two. Its value is the reciprocal of the attained maximum of the
three-aggregate SDP with both lower and upper diagonal constraints. -/
theorem actual_annular_cosine_perspective_optimum (W : Submodule ℝ H) [FiniteDimensional ℝ W]
    (hd : 2 ≤ finrank ℝ W) (S F : Finset I) (hs : S.Nonempty) (hc : F.card = S.card)
    (p : I → H) (hp : ∀ i, p i ∈ Wᗮ) (l R : I → ℝ) (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i)
    (hpos : ∀ z : I → W, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) →
      let g (i : I) := p i + (z i : H)
      0 < ⟪Conditioned.centered S g, Conditioned.centered F g⟫_ℝ) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let lab := rowGroup S F
    let w := rowScale a b S F
    ∃ u : ℝ, 0 < u ∧ IsGreatest (annularPerspectiveValues (Conditioned.centered S p)
      (Conditioned.centered F p) a b (groupLower lab w l R) (groupUpper lab w R)) u ∧
      IsLeast {c : ℝ | ∃ z : I → W, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧
        let g (i : I) := p i + (z i : H)
        Pairwise.normalizedDot (Conditioned.centered S g) (Conditioned.centered F g) = c} u⁻¹ := by
  intro a b lab w
  let P := Conditioned.centered S p
  let T := Conditioned.centered F p
  let lo := groupLower lab w l R
  let hi := groupUpper lab w R
  let mat (z : I → W) := gram ℝ (groups lab w z)
  have hL i : 0 ≤ lo i := lowerRadius_nonneg ..
  have hU i : 0 ≤ hi i := (hL i).trans (lowerRadius_le_sum _ _ _
    (fun j ↦ mul_nonneg (abs_nonneg _) (hl j))
    (fun j ↦ mul_le_mul_of_nonneg_left (hu j) (abs_nonneg _)))
  have admissible (z : I → W) (hz : ∀ i, ‖z i‖ ∈ Icc (l i) (R i)) :
      radialGram lo hi (mat z) :=
    (radial_gram_iff lo hi hL hU _).mpr
      ((group_realization_iff hd lab w l R hl hu _).mp ⟨z,hz,rfl⟩)
  obtain ⟨z,hz,_,hmin⟩ := actualCenteredCosineMinimum W hd S F hs hc p hp l R hl hu hpos
  have hQ := admissible z hz
  have hC : 0 < totalDot P T a b (mat z) :=
    (centeredAggregateForms W S F hc p hp z).1 ▸ hpos z hz
  let c := totalCosine P T a b (mat z)
  have hcpos : 0 < c := div_pos hC (denom_pos_of_dot_pos P T a b _ hC)
  have hleast : IsLeast (totalCosine P T a b '' {Q | radialGram lo hi Q}) c := by
    dsimp only at hmin
    rw [← (centeredAggregateForms W S F hc p hp z).2] at hmin
    exact hmin
  refine ⟨c⁻¹,inv_pos.mpr hcpos,⟨(annularPerspectiveValues_iff P T a b lo hi _).mpr
    ⟨(inv_pos.mpr hcpos).le,mat z,hQ,hC,le_rfl⟩,?_⟩,?_⟩
  · intro v hv
    obtain ⟨_,Q,hQ',_,hvQ⟩ := (annularPerspectiveValues_iff P T a b lo hi v).mp hv
    have hcQ := hleast.2 ⟨Q,hQ',rfl⟩
    exact hvQ.trans ((inv_le_inv₀ (hcpos.trans_le hcQ) hcpos).mpr hcQ)
  · rw [inv_inv]
    refine ⟨⟨z,hz,(centeredAggregateForms W S F hc p hp z).2.symm⟩,?_⟩
    rintro v ⟨z',hz',rfl⟩
    rw [← (centeredAggregateForms W S F hc p hp z').2]
    exact hleast.2 ⟨mat z',admissible z' hz',rfl⟩

end GradientSelection.Centered
