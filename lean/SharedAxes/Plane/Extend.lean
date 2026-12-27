module

public import SharedAxes.Endpoint.Rays
public import SharedAxes.ImageAxes

/-! Extend prescribed orthogonal directions through the image of the supplied factor. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix Finset Endpoint

private theorem map_sparse_sum {ι : Type*} [Fintype ι] (v : ι → ℝ)
    (hs : ∀ i j, v i ≠ 0 → v j ≠ 0 → i = j) (f : ℝ → ℝ) (hf : f 0 = 0) :
    f (∑ i, v i) = ∑ i, f (v i) := by
  classical
  by_cases h : ∃ i, v i ≠ 0
  · obtain ⟨i, hi⟩ := h
    have hz (j : ι) (hj : j ≠ i) : v j = 0 :=
      Classical.byContradiction fun hn ↦ hj (hs j i hn hi)
    rw [sum_eq_single_of_mem i (mem_univ i) (fun j _ hj ↦ hz j hj),
      sum_eq_single_of_mem i (mem_univ i) (fun j _ hj ↦ by rw [hz j hj, hf])]
  · have hz (i : ι) : v i = 0 := Classical.byContradiction fun hi ↦ h ⟨i, hi⟩
    simp [hz, hf]

/-- A partial matching with orthonormal columns has unit absolute column sums.
Because each row uses at most one source coordinate, it preserves entrywise costs. -/
private theorem matching_isometry_entrySum {m r n : ℕ} {T : Matrix (Fin m) (Fin r) ℝ}
    (hm : PartialMatching T) (ht : Tᵀ * T = 1) (Z : Matrix (Fin r) (Fin n) ℝ) :
    entrySum (T * Z) = entrySum Z := by
  have col (a : Fin r) : (∑ i, |T i a|) = 1 := by
    apply (sq_eq_sq₀ (sum_nonneg fun i _ ↦ abs_nonneg (T i a)) zero_le_one).mp
    calc
      _ = ∑ i, |T i a| ^ 2 := map_sparse_sum _ (fun i j hi hj ↦
        hm.2 a i j (abs_ne_zero.mp hi) (abs_ne_zero.mp hj)) (· ^ 2) (by simp)
      _ = _ := by
        simp only [sq_abs, one_pow]
        simpa only [pow_two, Matrix.mul_apply, transpose_apply, one_apply_eq]
          using congrFun (congrFun ht a) a
  have row (i : Fin m) (j : Fin n) : |(T * Z) i j| = ∑ a, |T i a| * |Z a j| := by
    simpa only [Matrix.mul_apply, abs_mul] using
      map_sparse_sum (fun a ↦ T i a * Z a j) (fun a b ha hb ↦
        hm.1 i a b (left_ne_zero_of_mul ha) (left_ne_zero_of_mul hb)) abs abs_zero
  unfold entrySum
  calc
    _ = ∑ j, ∑ i, |(T * Z) i j| := sum_comm
    _ = ∑ j, ∑ a, |Z a j| := by
      refine sum_congr rfl fun j _ ↦ ?_
      simp only [row]
      rw [sum_comm]
      simp only [← sum_mul, col, one_mul]
    _ = _ := sum_comm

/-- Extend the columns of an isometry to ambient output axes. These axes make the
range of the supplied factor a coordinate subspace and preserve every entrywise cost. -/
theorem extend_axes {m k r : ℕ} (A : Matrix (Fin m) (Fin k) ℝ)
    (W : Matrix (Fin m) (Fin r) ℝ) (hw : Wᵀ * W = 1)
    (hs : ∀ E : Matrix (Fin m) (Fin m) ℝ, E * A = A → E * W = W) :
    ∃ (P : Axes m) (d : Fin m → ℝ) (H : Matrix (Fin k) (Fin m) ℝ),
      diagonal d * (P.valᵀ * A) = P.valᵀ * A ∧ (P.valᵀ * A) * H = diagonal d ∧
        ∀ {n : ℕ} (Z : Matrix (Fin r) (Fin n) ℝ), entrySum (P.valᵀ * W * Z) = entrySum Z := by
  obtain ⟨E, J, he, hea, hj⟩ := range_projector A
  let family : Unit ⊕ Fin r → Matrix (Fin m) (Fin m) ℝ := Sum.elim (fun _ ↦ E) (ray W)
  have her (j : Fin r) : Commute E (ray W j) :=
    eigen_ray he (c := 1) (by simpa using hs E hea) j
  have hsym : ∀ i, (family i).IsHermitian := by
    rintro (u | i)
    · exact he
    · exact ray_symm W i
  have hcomm : ∀ i j, Commute (family i) (family j) := by
    rintro (u | i) (v | j)
    · exact Commute.refl E
    · exact her j
    · exact (her i).symm
    · by_cases h : i = j
      · subst j
        exact Commute.refl _
      · exact ray_comm (by rw [hw, one_apply_ne h])
  obtain ⟨P, hp⟩ := exists_common_diagonal_family family hsym hcomm
  have ht : (P.valᵀ * W)ᵀ * (P.valᵀ * W) = 1 := by
    simp only [transpose_mul, transpose_transpose, Matrix.mul_assoc,
      ← Matrix.mul_assoc P.val P.valᵀ, axes_mul_transpose, Matrix.one_mul, hw]
  have hm : PartialMatching (P.valᵀ * W) := by
    apply ray_matching
    · rw [gram, transpose_transpose, ht]
      exact isDiag_one
    · intro j
      rw [← ray_rotated]
      exact hp (.inr j)
  obtain ⟨hfix, hfactor⟩ := image_equations hea hj P (hp (.inl ()))
  exact ⟨P, diag (inBasis P E), J * P.val, hfix, hfactor,
    fun Z ↦ matching_isometry_entrySum hm ht Z⟩

end SharedAxes.Plane
