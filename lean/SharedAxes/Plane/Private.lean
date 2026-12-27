module

public import SharedAxes.Plane.Private.Alignment
public import SharedAxes.Plane.Private.Lower
import Mathlib.Tactic.FinCases

/-! The best private axes at a fixed pair of output axes in the plane tradeoff theorem. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix

private theorem entrySum_two_rows {n : ℕ} (R : Matrix (Fin 2) (Fin n) ℝ)
    (i j : Fin 2) (hij : i ≠ j) : entrySum R = (∑ k, |R i k|) + ∑ k, |R j k| := by
  rw [entrySum, Fin.sum_univ_two]
  fin_cases i <;> fin_cases j <;> first | exact (hij rfl).elim | rfl | exact add_comm _ _

/-- Aligning the longer row attains the least possible entrywise charge over all
private orthogonal bases. Here `area` is the nonnegative square root of the row
Gram determinant. The formula also covers collinear rows and a zero shorter row. -/
theorem private_minimum {n : ℕ} (R : Matrix (Fin 2) (Fin n) ℝ) (i j : Fin 2)
    (hij : i ≠ j) {c area : ℝ} (hc : 0 < c) (ha : 0 ≤ area) (hii : gram R i i = c ^ 2)
    (he : gram R j j ≤ c ^ 2)
    (hdet : gram R i i * gram R j j - (gram R i j) ^ 2 = area ^ 2) :
    IsLeast (Set.range (fun Q : Axes n ↦ entrySum (R * Q.val))) (c + (area + |gram R i j|) / c) := by
  have lower (Q : Axes n) : c + (area + |gram R i j|) / c ≤ entrySum (R * Q.val) := by
    have hgram : gram (R * Q.val) = gram R := by
      simp only [gram, transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Q.val Q.valᵀ,
        axes_mul_transpose, Matrix.one_mul]
    rw [entrySum_two_rows _ i j hij]
    simpa only [hgram] using Private.lower (R * Q.val) i j hc ha
      (by rwa [hgram]) (by rwa [hgram]) (by rwa [hgram])
  obtain ⟨Q, hQ⟩ := Private.align R i j hc ha hii hdet
  refine ⟨⟨Q, le_antisymm ?_ (lower Q)⟩, ?_⟩
  · exact (entrySum_two_rows (R * Q.val) i j hij).trans_le hQ
  · rintro _ ⟨P, rfl⟩
    exact lower P

end SharedAxes.Plane
