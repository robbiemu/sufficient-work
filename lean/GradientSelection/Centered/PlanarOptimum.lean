module

public import GradientSelection.Centered.Aggregates
public import GradientSelection.Pairwise.Angles

/-! An attained rank-two optimizer for the three-aggregate positive-cosine problem. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix Module Set
open scoped InnerProductSpace Matrix

variable {H E : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
  [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Closed length intervals and their Gram-diagonal equivalents. -/
def radial (lo hi : Fin 3 → ℝ) (r : Fin 3 → E) : Prop :=
  ∀ i, ‖r i‖ ∈ Icc (lo i) (hi i)

def radialGram (lo hi : Fin 3 → ℝ) (Q : Matrix (Fin 3) (Fin 3) ℝ) : Prop :=
  Q.PosSemidef ∧ ∀ i, Q i i ∈ Icc (lo i ^ 2) (hi i ^ 2)

theorem radial_gram_iff (lo hi : Fin 3 → ℝ) (hl : ∀ i, 0 ≤ lo i) (hu : ∀ i, 0 ≤ hi i)
    (r : Fin 3 → E) : radialGram lo hi (gram ℝ r) ↔ radial lo hi r := by
  simp only [radialGram, posSemidef_gram, true_and, radial, Set.mem_Icc, gram_apply,
    real_inner_self_eq_norm_sq, sq_le_sq₀ (hl _) (norm_nonneg _), sq_le_sq₀ (norm_nonneg _) (hu _)]

private theorem flatten_rows (r : Fin 3 → E) :
    ∃ v : Fin 3 → Plane, (∀ i, ‖v i‖ = ‖r i‖) ∧
      Flattened (r 0) (r 1) (r 2) (v 0) (v 1) (v 2) := by
  obtain ⟨x, y, z, hf⟩ := exists_planar_flattening (r 0) (r 1) (r 2)
  refine ⟨![x,y,z], ?_, hf⟩
  intro i
  fin_cases i
  · exact hf.norm_x
  · exact hf.norm_y
  · exact hf.norm_z

private theorem plane_dominates_gram (p q : H) {a b : ℝ} (hab : a*b ≤ 0)
    {lo hi : Fin 3 → ℝ} (hl : ∀ i, 0 ≤ lo i) (hu : ∀ i, 0 ≤ hi i)
    (hpos : ∀ r : Fin 3 → Plane, radial lo hi r → 0 < totalDot p q a b (gram ℝ r))
    {Q : Matrix (Fin 3) (Fin 3) ℝ} (hQ : radialGram lo hi Q) :
    ∃ v : Fin 3 → Plane, radial lo hi v ∧
      totalCosine p q a b (gram ℝ v) ≤ totalCosine p q a b Q := by
  obtain ⟨r, rfl⟩ := (Conditioned.exists_gram_iff (W := EuclideanSpace ℝ (Fin 3)) Q).mpr
    ⟨hQ.1, by simpa using Q.rank_le_card_width⟩
  obtain ⟨v, hn, hf⟩ := flatten_rows r
  have hr := (radial_gram_iff lo hi hl hu r).mp hQ
  have hv : radial lo hi v := fun i ↦ hn i ▸ hr i
  exact ⟨v, hv, flattened_cosine_le p q hab hf ((hpos _ hv).trans_le (flattened_dot_le p q a b hf))⟩

private theorem plane_radial_compact (lo hi : Fin 3 → ℝ) :
    IsCompact {r : Fin 3 → Plane | radial lo hi r} := by
  apply isCompact_pi_infinite (s := fun i ↦ {x : Plane | ‖x‖ ∈ Icc (lo i) (hi i)})
  intro i
  refine (isCompact_closedBall (0 : Plane) (hi i)).of_isClosed_subset (isClosed_Icc.preimage continuous_norm) ?_
  intro x hx
  simpa using hx.2

private theorem cosine_continuousOn (p q : H) (a b : ℝ) (lo hi : Fin 3 → ℝ)
    (hpos : ∀ r : Fin 3 → Plane, radial lo hi r → 0 < totalDot p q a b (gram ℝ r)) :
    ContinuousOn (fun r : Fin 3 → Plane ↦ totalCosine p q a b (gram ℝ r))
      {r | radial lo hi r} := by
  apply ContinuousOn.div
  · simp only [totalDot, gramForm_gram, update]
    fun_prop
  · simp only [totalNormSq, gramForm_gram, update]
    fun_prop
  · exact fun r hr ↦ (denom_pos_of_dot_pos p q a b r (hpos r hr)).ne'

/-- Under uniform positive dot in the plane, an admissible planar triple minimizes cosine
over every unrestricted PSD three-by-three Gram with the given diagonal bounds. -/
theorem positiveCosinePlanarOptimum (p q : H) {a b : ℝ} (hab : a*b ≤ 0)
    (lo hi : Fin 3 → ℝ) (hl : ∀ i, 0 ≤ lo i) (hlu : ∀ i, lo i ≤ hi i)
    (hpos : ∀ r : Fin 3 → Plane, radial lo hi r → 0 < totalDot p q a b (gram ℝ r)) :
    ∃ v : Fin 3 → Plane, radial lo hi v ∧
      IsLeast (totalCosine p q a b '' {Q | radialGram lo hi Q}) (totalCosine p q a b (gram ℝ v)) := by
  have hu (i) := (hl i).trans (hlu i)
  have hne : {r : Fin 3 → Plane | radial lo hi r}.Nonempty := by
    refine ⟨fun i ↦ !₂[lo i,0], fun i ↦ ?_⟩
    have hn : ‖(!₂[lo i,0] : Plane)‖ = lo i := by
      apply (sq_eq_sq₀ (norm_nonneg _) (hl i)).mp
      simp [plane_norm_sq]
    simpa [hn] using hlu i
  obtain ⟨v, hv, hmin⟩ := (plane_radial_compact lo hi).exists_isMinOn hne
    (cosine_continuousOn p q a b lo hi hpos)
  refine ⟨v, hv, ⟨⟨gram ℝ v, (radial_gram_iff lo hi hl hu v).mpr hv, rfl⟩, ?_⟩⟩
  rintro _ ⟨Q, hQ, rfl⟩
  obtain ⟨w, hw, hle⟩ := plane_dominates_gram p q hab hl hu hpos hQ
  exact (hmin hw).trans hle

/-- The optimizer's Gram has a realization in each specified residual space of dimension
at least two. Its rank is bounded by the dimension of its actual planar witness. -/
theorem plane_gram_in_ambient [FiniteDimensional ℝ E] (hd : 2 ≤ finrank ℝ E) (v : Fin 3 → Plane) :
    ∃ r : Fin 3 → E, gram ℝ r = gram ℝ v := by
  refine (Conditioned.exists_gram_iff (W := E) _).mpr ⟨posSemidef_gram ℝ v, ?_⟩
  exact (Conditioned.gram_rank_le v).trans (by simpa using hd)

/-- The Gram cosine is the actual cosine of the two visible-plus-unread updates in one
ambient space. -/
theorem totalCosine_eq_actual (W : Submodule ℝ H) (p q : H) (hp : p ∈ Wᗮ) (hq : q ∈ Wᗮ)
    (a b : ℝ) (r : Fin 3 → W) :
    totalCosine p q a b (gram ℝ r) =
      Pairwise.normalizedDot (p + ((update a b r : W) : H)) (q + ((update b a r : W) : H)) := by
  have normPart (u : H) (hu : u ∈ Wᗮ) (v : W) : √(‖u‖ ^ 2 + ‖v‖ ^ 2) = ‖u + (v : H)‖ := by
    rw [← Real.sqrt_sq (norm_nonneg (u + (v : H))), norm_add_sq_real,
      Submodule.inner_left_of_mem_orthogonal v.property hu, mul_zero, add_zero]
    rfl
  rw [totalCosine, totalDot, totalNormSq, totalNormSq, gramForm_gram, gramForm_gram, gramForm_gram,
    real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, normPart p hp, normPart q hq,
    Pairwise.normalizedDot, inner_add_left, inner_add_right, inner_add_right,
    Submodule.inner_left_of_mem_orthogonal (update b a r).property hp,
    Submodule.inner_right_of_mem_orthogonal (update a b r).property hq, add_zero, zero_add]
  rfl

end GradientSelection.Centered
