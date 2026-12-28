module

public import SharedAxes.Plane.Compression.Reflection

/-! Removing extra output coordinates in the plane tradeoff theorem. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix Finset

/-- Keep two rows representing the tail, add the next row, and eliminate one
coordinate by reflection. Preserving the column Gram works for every tail,
even when the tail has lost rank. -/
theorem two_rows {m : ℕ} (U : Matrix (Fin m) (Fin 2) ℝ) :
    ∃ V : Matrix (Fin 2) (Fin 2) ℝ, Vᵀ * V = Uᵀ * U ∧
      ∀ z : Fin 2 → ℝ, (∑ i, |(V *ᵥ z) i|) ≤ ∑ i, |(U *ᵥ z) i| := by
  induction m with
  | zero =>
    refine ⟨0, ?_, fun _ ↦ by simp⟩
    ext p q
    simp [Matrix.mul_apply]
  | succ m ih =>
    let T := U.submatrix Fin.succ id
    obtain ⟨V, hV, hVl⟩ := ih T
    let W : Matrix (Fin 3) (Fin 2) ℝ := Fin.cons (U 0) V
    obtain ⟨Q, hQ, hQl⟩ := Compression.three_rows W
    refine ⟨Q, hQ.trans ?_, fun z ↦ (hQl z).trans ?_⟩
    · ext p q
      change (∑ k, W k p * W k q) = ∑ k, U k p * U k q
      rw [Fin.sum_univ_succ (fun k ↦ W k p * W k q),
        Fin.sum_univ_succ (fun k ↦ U k p * U k q)]
      exact congrArg (U 0 p * U 0 q + ·) (congrFun (congrFun hV p) q)
    · rw [Fin.sum_univ_succ (fun k ↦ |(W *ᵥ z) k|),
        Fin.sum_univ_succ (fun k ↦ |(U *ᵥ z) k|)]
      exact add_le_add le_rfl (hVl z)

/-- Every isometric embedding of the plane admits a single orthogonal pair of
axes with no larger absolute coordinate sum on any plane vector. -/
theorem compress {m : ℕ} (U : Matrix (Fin m) (Fin 2) ℝ) (hu : Uᵀ * U = 1) :
    ∃ P : Axes 2, ∀ z : Fin 2 → ℝ, (∑ i, |(P.valᵀ *ᵥ z) i|) ≤ ∑ i, |(U *ᵥ z) i| := by
  obtain ⟨V, hV, hbound⟩ := two_rows U
  let P : Axes 2 := ⟨Vᵀ, (mem_orthogonalGroup_iff _ _).mpr (by
    rw [transpose_transpose, hV, hu])⟩
  exact ⟨P, by simpa only [P, transpose_transpose] using hbound⟩

/-- The same axes work for all columns of every product, regardless of its
number of columns. -/
theorem compress_columns {m : ℕ} (U : Matrix (Fin m) (Fin 2) ℝ) (hu : Uᵀ * U = 1) :
    ∃ P : Axes 2, ∀ {n : ℕ} (Z : Matrix (Fin 2) (Fin n) ℝ),
      entrySum (P.valᵀ * Z) ≤ entrySum (U * Z) := by
  obtain ⟨P, hp⟩ := compress U hu
  refine ⟨P, fun {n} Z ↦ ?_⟩
  unfold entrySum
  calc
    _ = ∑ j, ∑ i, |(P.valᵀ * Z) i j| := sum_comm
    _ ≤ ∑ j, ∑ i, |(U * Z) i j| := sum_le_sum fun j _ ↦ hp (Z.col j)
    _ = _ := sum_comm

end SharedAxes.Plane
