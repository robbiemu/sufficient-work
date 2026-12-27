module

public import SharedAxes.Nuclear

/-! A rectangular isometric embedding of the output preserves both terms of the
nuclear floor. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix

variable {m r n : ℕ}

private theorem pairing_pullback (U : Matrix (Fin m) (Fin r) ℝ)
    (W : Matrix (Fin m) (Fin n) ℝ) (C : Matrix (Fin r) (Fin n) ℝ) :
    pairing W (U * C) = pairing (Uᵀ * W) C := by
  change trace (W * (U * C)ᵀ) = trace (Uᵀ * W * Cᵀ)
  rw [transpose_mul, ← Matrix.mul_assoc, trace_mul_cycle]

private theorem nuclear_left_of_contraction {U : Matrix (Fin m) (Fin r) ℝ}
    (hU : Contraction U) (C : Matrix (Fin r) (Fin n) ℝ) :
    nuclearNorm (U * C) ≤ nuclearNorm C := by
  obtain ⟨W, hW, _, he⟩ := exists_nuclear_dual (U * C)
  rw [← he, pairing_pullback]
  exact pairing_le_nuclearNorm C (hU.transpose.comp hW)

/-- An isometry and its transpose are contractions. Applying the dual bound
in each direction shows that an isometric embedding preserves the nuclear norm. -/
theorem isometry_nuclear (U : Matrix (Fin m) (Fin r) ℝ) (hu : Uᵀ * U = 1)
    (C : Matrix (Fin r) (Fin n) ℝ) : nuclearNorm (U * C) = nuclearNorm C := by
  have hU : Contraction U := by
    intro x
    have h : (U *ᵥ x) ⬝ᵥ (U *ᵥ x) = x ⬝ᵥ ((Uᵀ * U) *ᵥ x) := by
      rw [← mulVec_mulVec, dotProduct_transpose_mulVec]
    rw [h, hu, one_mulVec]
  apply le_antisymm (nuclear_left_of_contraction hU C)
  simpa only [← Matrix.mul_assoc, hu, Matrix.one_mul] using
    nuclear_left_of_contraction hU.transpose (U * C)

/-- Left multiplication by a matrix with orthonormal columns preserves squared
Frobenius norm. -/
theorem isometry_pairing (U : Matrix (Fin m) (Fin r) ℝ) (hu : Uᵀ * U = 1)
    (C : Matrix (Fin r) (Fin n) ℝ) : pairing (U * C) (U * C) = pairing C C := by
  rw [pairing_pullback, ← Matrix.mul_assoc, hu, Matrix.one_mul]

end SharedAxes.Plane
