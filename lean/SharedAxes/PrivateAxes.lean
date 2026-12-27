module

public import SharedAxes.Bases

/-! Private orthogonal bases place all nonzero orthogonal rows on distinct coordinates. -/

@[expose] public section

namespace SharedAxes

open Matrix
open scoped BigOperators

variable {m n a b : ℕ}

def rowVector (T : Matrix (Fin m) (Fin n) ℝ) (i : Fin m) : EuclideanSpace ℝ (Fin n) :=
  WithLp.toLp 2 (T i)

theorem row_inner (T : Matrix (Fin m) (Fin n) ℝ) (i k : Fin m) :
    inner ℝ (rowVector T i) (rowVector T k) = gram T i k := by
  simp [rowVector, gram, EuclideanSpace.inner_toLp_toLp, Matrix.mul_apply, dotProduct, mul_comm]

/-- Every active vector gets a distinct coordinate of a full basis, even if there are more
rows than columns. -/
theorem basis_for_orthogonal_vectors (v : Fin m → EuclideanSpace ℝ (Fin n))
    (hv : Pairwise fun i k ↦ inner ℝ (v i) (v k) = 0) :
    ∃ (b : OrthonormalBasis (Fin n) ℝ (EuclideanSpace ℝ (Fin n)))
      (index : {i // v i ≠ 0} ↪ Fin n), ∀ i, v i.val = ‖v i.val‖ • b (index i) := by
  classical
  let w (i : {i // v i ≠ 0}) := ‖v i.val‖⁻¹ • v i.val
  have hw : Orthonormal ℝ w := by
    constructor
    · intro i
      simp [w, norm_smul, norm_ne_zero_iff.mpr i.property]
    · intro i k hik
      simp [w, real_inner_smul_left, real_inner_smul_right, hv (fun h ↦ hik (Subtype.ext h))]
  obtain ⟨Y, b₀, hY, hb₀⟩ := hw.toSubtypeRange.exists_orthonormalBasis_extension
  let e : (↥Y) ≃ Fin n := Fintype.equivFinOfCardEq (by
    simpa using (Module.finrank_eq_card_basis b₀.toBasis).symm)
  let f (i : {i // v i ≠ 0}) : ↥Y := ⟨w i, hY ⟨i, rfl⟩⟩
  let index : {i // v i ≠ 0} ↪ Fin n := ⟨fun i ↦ e (f i), fun i k he ↦
    hw.linearIndependent.injective (congrArg Subtype.val (e.injective he))⟩
  refine ⟨b₀.reindex e, index, fun i ↦ ?_⟩
  have hb : b₀ (f i) = w i := congrFun hb₀ (f i)
  change v i.val = ‖v i.val‖ • (b₀.reindex e) (e (f i))
  rw [OrthonormalBasis.reindex_apply, e.symm_apply_apply, hb]
  simp [w, smul_smul, norm_ne_zero_iff.mpr i.property]

/-- The private rotation also identifies the entry sum as the sum of the row lengths. -/
theorem align_orthogonal_rows (T : Matrix (Fin m) (Fin n) ℝ) (hT : (gram T).IsDiag) :
    ∃ Q : Axes n, PartialMatching (T * Q.val) ∧
      ∀ i, ∑ j, |(T * Q.val) i j| = ‖rowVector T i‖ := by
  classical
  let v := rowVector T
  have hv : Pairwise fun i k ↦ inner ℝ (v i) (v k) = 0 :=
    fun _ _ hik ↦ (row_inner T _ _).trans (hT hik)
  obtain ⟨b, index, hb⟩ := basis_for_orthogonal_vectors v hv
  let Q := basisAxes b
  have coord (i : Fin m) (j : Fin n) : (T * Q.val) i j = inner ℝ (b j) (v i) := by
    change (∑ t, T i t * b j t) = inner ℝ (b j) (rowVector T i)
    simp [rowVector, EuclideanSpace.inner_eq_star_dotProduct, dotProduct]
  have active (i : {i // v i ≠ 0}) (j : Fin n) :
      (T * Q.val) i j = if j = index i then ‖v i‖ else 0 := by
    rw [coord]
    conv_lhs => rw [hb i, real_inner_smul_right, orthonormal_iff_ite.mp b.orthonormal]
    split_ifs <;> simp
  have active_of_entry {i : Fin m} {j : Fin n} (hne : (T * Q.val) i j ≠ 0) : v i ≠ 0 :=
    fun hz ↦ hne (by rw [coord, hz, inner_zero_right])
  have column_of_entry {i : Fin m} {j : Fin n} (hne : (T * Q.val) i j ≠ 0) :
      j = index ⟨i, active_of_entry hne⟩ := by
    by_contra hj
    exact hne ((active ⟨i, active_of_entry hne⟩ j).trans (ite_eq_right hj))
  refine ⟨Q, ⟨fun _ _ _ hj hk ↦ (column_of_entry hj).trans (column_of_entry hk).symm, ?_⟩, ?_⟩
  · intro j i k hi hk
    exact congrArg Subtype.val (index.injective ((column_of_entry hi).symm.trans (column_of_entry hk)))
  · intro i
    by_cases hi : v i = 0
    · change _ = ‖v i‖
      simp [coord, hi]
    · have he := active ⟨i, hi⟩
      change ∑ j, |(T * Q.val) i j| = ‖v i‖
      simp [he, apply_ite abs, abs_of_nonneg (norm_nonneg _)]

theorem gram_left_axes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) :
    gram (P.valᵀ * C) = inBasis P (gram C) := by
  simp [gram, inBasis, transpose_mul, Matrix.mul_assoc]

/-- One shared left rotation and two private right rotations suffice precisely at commutation. -/
theorem matching_axes_iff_commuting_grams (C : Matrix (Fin m) (Fin a) ℝ)
    (D : Matrix (Fin m) (Fin b) ℝ) :
    (∃ (P : Axes m) (Q : Axes a) (R : Axes b),
      PartialMatching (inAxes P C Q) ∧ PartialMatching (inAxes P D R)) ↔
      Commute (gram C) (gram D) := by
  rw [← common_diagonal_iff_commuting_grams]
  constructor
  · rintro ⟨P, Q, R, hC, hD⟩
    refine ⟨P, ?_, ?_⟩
    · rw [← gram_inAxes P C Q]
      exact hC.gram_isDiag
    · rw [← gram_inAxes P D R]
      exact hD.gram_isDiag
  · rintro ⟨P, hC, hD⟩
    rw [← gram_left_axes] at hC hD
    obtain ⟨Q, hmC, _⟩ := align_orthogonal_rows _ hC
    obtain ⟨R, hmD, _⟩ := align_orthogonal_rows _ hD
    exact ⟨P, Q, R, hmC, hmD⟩

end SharedAxes
