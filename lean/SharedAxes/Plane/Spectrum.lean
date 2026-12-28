module

public import SharedAxes.Geometry.Nuclear
public import SharedAxes.Plane.Spectrum.Isometry
import Mathlib.Tactic.FinCases

/-! The two ordered singular values and their output axes in the plane tradeoff. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix

variable {n : ℕ}

/-- The singular values of a two-row matrix, ordered along the columns of an
orthogonal basis of its output plane. -/
structure Spectrum (C : Matrix (Fin 2) (Fin n) ℝ) where
  axes : Axes 2
  a : ℝ
  b : ℝ
  nonneg : 0 ≤ b
  ordered : b ≤ a
  eq : inBasis axes (gram C) = diagonal ![a ^ 2, b ^ 2]

private theorem row_norm_sq (T : Matrix (Fin 2) (Fin n) ℝ) (i : Fin 2) :
    ‖rowVector T i‖ ^ 2 = gram T i i :=
  (real_inner_self_eq_norm_sq _).symm.trans (row_inner T i i)

/-- In an ordered eigenbasis of the output Gram, the orthogonal row lengths
give its two singular values, including multiplicities and zeros. -/
theorem spectrum (C : Matrix (Fin 2) (Fin n) ℝ) : Nonempty (Spectrum C) := by
  let h := isSymmetric_toEuclideanLin_iff.mpr (gram_hermitian C)
  have hd : Module.finrank ℝ (EuclideanSpace ℝ (Fin 2)) = 2 := by simp
  let P := basisAxes (h.eigenvectorBasis hd)
  let T := P.valᵀ * C
  have hP : inBasis P (gram C) = diagonal (h.eigenvalues hd) :=
    inBasis_of_eigenvectors _ _ _ (h.apply_eigenvectorBasis hd)
  have hlen (i : Fin 2) : ‖rowVector T i‖ ^ 2 = h.eigenvalues hd i := by
    rw [row_norm_sq, show gram T = _ from (gram_left_axes P C).trans hP, diagonal_apply_eq]
  refine ⟨⟨P, ‖rowVector T 0‖, ‖rowVector T 1‖, norm_nonneg _, ?_, ?_⟩⟩
  · apply le_of_sq_le_sq _ (norm_nonneg _)
    rw [hlen, hlen]
    exact h.eigenvalues_antitone hd (by decide : (0 : Fin 2) ≤ 1)
  · rw [hP]
    congr 1
    funext i
    fin_cases i <;> exact (hlen _).symm

/-- Aligning the two orthogonal rows on private axes turns their lengths into
the entrywise sum of a partial matching, which is the nuclear norm. -/
theorem Spectrum.nuclear {C : Matrix (Fin 2) (Fin n) ℝ} (s : Spectrum C) :
    nuclearNorm C = s.a + s.b := by
  let T := s.axes.valᵀ * C
  have hT : gram T = diagonal ![s.a ^ 2, s.b ^ 2] := (gram_left_axes _ _).trans s.eq
  have hlen (i : Fin 2) : ‖rowVector T i‖ ^ 2 = ![s.a ^ 2, s.b ^ 2] i := by
    rw [row_norm_sq, hT, diagonal_apply_eq]
  obtain ⟨Q, hm, he⟩ := align_orthogonal_rows T (hT ▸ isDiag_diagonal _)
  calc
    nuclearNorm C = nuclearNorm (inAxes s.axes C Q) := (nuclear_inAxes _ _ _).symm
    _ = entrySum (T * Q.val) := nuclear_of_matching hm
    _ = s.a + s.b := by
      rw [entrySum, Fin.sum_univ_two, he, he]
      exact congrArg₂ (· + ·)
        ((sq_eq_sq₀ (norm_nonneg _) (s.nonneg.trans s.ordered)).mp (hlen 0))
        ((sq_eq_sq₀ (norm_nonneg _) s.nonneg).mp (hlen 1))

/-- The squared Frobenius norm is the trace of the diagonalized output Gram. -/
theorem Spectrum.energy {C : Matrix (Fin 2) (Fin n) ℝ} (s : Spectrum C) :
    pairing C C = s.a ^ 2 + s.b ^ 2 := by
  change trace (gram C) = _
  calc
    trace (gram C) = trace (inBasis s.axes (gram C)) := by
      rw [inBasis, trace_mul_cycle, axes_mul_transpose, Matrix.one_mul]
    _ = s.a ^ 2 + s.b ^ 2 := by rw [s.eq, trace_diagonal, Fin.sum_univ_two]; rfl

end SharedAxes.Plane
