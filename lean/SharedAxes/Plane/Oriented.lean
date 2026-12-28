module

public import SharedAxes.Plane.Angles
public import SharedAxes.Plane.Cost
public import SharedAxes.Plane.Private
public import SharedAxes.Plane.Spectrum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! For fixed output axes, optimize over the entire private orthogonal group.
The two diagonal entries, the unsigned off-diagonal entry and the area of
the row parallelogram are enough, including at a tie between row lengths. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Finset Real

variable {m n k : ℕ}

namespace Spectrum

variable {C : Matrix (Fin 2) (Fin n) ℝ} (s : Spectrum C) (P : Axes 2)

/-- Undo the Gram diagonalization to express the two rotated rows. -/
theorem rotate :
    gram (P.valᵀ * C) =
      (P.valᵀ * s.axes.val) * diagonal ![s.a^2, s.b^2] * (P.valᵀ * s.axes.val)ᵀ := by
  rw [gram_left_axes, ← s.eq]
  simp only [inBasis, transpose_mul, transpose_transpose, Matrix.mul_assoc,
    ← Matrix.mul_assoc s.axes.val s.axes.valᵀ, axes_mul_transpose, Matrix.one_mul]

theorem entry (i j : Fin 2) :
    gram (P.valᵀ * C) i j =
      (P.valᵀ * s.axes.val) i 0 * s.a^2 * (P.valᵀ * s.axes.val) j 0 +
      (P.valᵀ * s.axes.val) i 1 * s.b^2 * (P.valᵀ * s.axes.val) j 1 := by
  rw [s.rotate, Matrix.mul_apply, Fin.sum_univ_two, mul_diagonal, mul_diagonal]
  rfl

theorem row_square (i : Fin 2) :
    gram (P.valᵀ * C) i i = s.a^2 * |(P.valᵀ * s.axes.val) i 0|^2 +
      s.b^2 * |(P.valᵀ * s.axes.val) i 1|^2 := by
  rw [s.entry, sq_abs, sq_abs]
  ring

theorem cross (i j : Fin 2) (hne : i ≠ j) :
    |gram (P.valᵀ * C) i j| =
      (s.a^2 - s.b^2) * |(P.valᵀ * s.axes.val) j 0| * |(P.valᵀ * s.axes.val) i 0| := by
  let V := P.valᵀ * s.axes.val
  have hV : V * Vᵀ = 1 := by
    simp only [V,transpose_mul,transpose_transpose,Matrix.mul_assoc,
      ← Matrix.mul_assoc s.axes.val s.axes.valᵀ, axes_mul_transpose, Matrix.one_mul,
      axes_transpose_mul]
  have h : V i 0 * V j 0 + V i 1 * V j 1 = 0 := by
    simpa only [Matrix.mul_apply,Fin.sum_univ_two,transpose_apply,one_apply_ne hne] using
      congrFun (congrFun hV i) j
  have hsq : 0 ≤ s.a^2 - s.b^2 := sub_nonneg.mpr (pow_le_pow_left₀ s.nonneg s.ordered _)
  have he : gram (P.valᵀ * C) i j = (s.a^2 - s.b^2) * V j 0 * V i 0 := by
    rw [s.entry]
    change V i 0 * s.a^2 * V j 0 + V i 1 * s.b^2 * V j 1 = _
    linarith only [congrArg (fun u ↦ u*s.b^2) h]
  rw [he,abs_mul,abs_mul,abs_of_nonneg hsq]

end Spectrum

private theorem shorter {a b x : ℝ} (hb : 0 ≤ b) (hle : b ≤ a)
    (hx : x ∈ Set.Icc 0 (π/4)) :
    a^2 * sin x^2 + b^2 * cos x^2 ≤ c a b x ^ 2 := by
  have ht := (Cost.tan_mem hx).2
  rw [tan_eq_sin_div_cos, div_le_iff₀ (Cost.cos_pos hx), one_mul] at ht
  have hsin := sin_nonneg_of_nonneg_of_le_pi hx.1 (by linarith [hx.2,pi_pos])
  rw [c_sq]
  linarith only [mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ hb hle 2))
    (sub_nonneg.mpr (pow_le_pow_left₀ hsin ht 2))]

private theorem area_sq (a b x : ℝ) :
    c a b x ^ 2 * (a^2 * sin x^2 + b^2 * cos x^2) -
      ((a^2 - b^2) * sin x * cos x)^2 = (a*b)^2 := by
  rw [c_sq]
  calc
    _ = (a*b)^2 * (sin x^2 + cos x^2)^2 := by ring
    _ = _ := by rw [sin_sq_add_cos_sq, one_pow, mul_one]

/-- In these output axes the best private charge depends only on the singular
values and the angle to the nearest axis. The minimum is attained. -/
theorem oriented_minimum {C : Matrix (Fin 2) (Fin n) ℝ} (s : Spectrum C) (h : s.b < s.a)
    (P : Axes 2) :
    IsLeast (Set.range (fun Q : Axes n ↦ entrySum (inAxes P C Q)))
      (fee s.a s.b (gap P s.axes)) := by
  obtain ⟨i,j,hij,hi,hi',hj,hj'⟩ := gap_entries P s.axes
  have hx := gap_mem P s.axes
  have hii : gram (P.valᵀ * C) i i = c s.a s.b (gap P s.axes)^2 := by
    rw [s.row_square,hi,hi',c_sq]
  have hjj := s.row_square P j
  rw [hj,hj'] at hjj
  have hcross := s.cross P i j hij
  rw [hj,hi] at hcross
  have he := hjj.le.trans (shorter s.nonneg s.ordered hx)
  have hdet : gram (P.valᵀ * C) i i * gram (P.valᵀ * C) j j -
      (gram (P.valᵀ * C) i j)^2 = (s.a*s.b)^2 := by
    rw [hii,hjj,← sq_abs (gram (P.valᵀ * C) i j),hcross,area_sq]
  have opt := private_minimum _ i j hij (c_pos s.nonneg h hx)
    (mul_nonneg (s.nonneg.trans s.ordered) s.nonneg) hii he hdet
  rw [hcross] at opt
  exact opt

end SharedAxes.Plane
