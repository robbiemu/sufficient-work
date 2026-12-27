module

public import SharedAxes.Bases
public import SharedAxes.Plane.Angles.Arc
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

/-! Plane frames and their first-column directions. Reflections can change the
sign of the second column but preserve the entry magnitudes used in the cost. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Real

/-- Acute angle between the first lines of two orthogonal frames. -/
def angle (P Q : Axes 2) : ℝ := arccos |(P.valᵀ * Q.val) 0 0|

/-- Distance between the unordered pairs of perpendicular lines. -/
def gap (P Q : Axes 2) : ℝ := min (angle P Q) (π / 2 - angle P Q)

namespace Angles

private theorem column_unit (P : Axes 2) (i : Fin 2) :
    P.val 0 i ^ 2 + P.val 1 i ^ 2 = 1 := by
  simpa only [Matrix.mul_apply, transpose_apply, Fin.sum_univ_two, one_apply_eq, sq] using
    congrFun (congrFun (axes_transpose_mul P) i) i

private theorem row_unit (P : Axes 2) (i : Fin 2) :
    P.val i 0 ^ 2 + P.val i 1 ^ 2 = 1 := by
  simpa only [Matrix.mul_apply, transpose_apply, Fin.sum_univ_two, one_apply_eq, sq] using
    congrFun (congrFun (axes_mul_transpose P) i) i

private theorem trig_of_unit {a b : ℝ} (h : a ^ 2 + b ^ 2 = 1) :
    cos (arccos a) = a ∧ sin (arccos a) = |b| := by
  have ha : |a| ≤ 1 := abs_le_of_sq_le_sq (by nlinarith only [h, sq_nonneg b]) zero_le_one
  refine ⟨cos_arccos (abs_le.mp ha).1 (abs_le.mp ha).2, ?_⟩
  rw [sin_arccos, show 1 - a ^ 2 = b ^ 2 by linarith only [h], sqrt_sq_eq_abs]

def HasDirection (P : Axes 2) (t : ℝ) : Prop := P.val 0 0 = cos t ∧ P.val 1 0 = sin t

theorem exists_direction (P : Axes 2) : ∃ t : ℝ, HasDirection P t := by
  obtain ⟨hc, hs⟩ := trig_of_unit (column_unit P 0)
  by_cases hb : 0 ≤ P.val 1 0
  · exact ⟨_, hc.symm, (hs.trans (abs_of_nonneg hb)).symm⟩
  · refine ⟨-arccos (P.val 0 0), ?_, ?_⟩
    · rw [cos_neg, hc]
    · rw [sin_neg, hs, abs_of_neg (lt_of_not_ge hb), neg_neg]

/-- Rotate the standard frame to realize a given first-column direction. -/
theorem exists_axes (t : ℝ) : ∃ P : Axes 2, HasDirection P t := by
  let R : Matrix (Fin 2) (Fin 2) ℝ := !![cos t, -sin t; sin t, cos t]
  have hR : R ∈ orthogonalGroup (Fin 2) ℝ := by
    apply (mem_orthogonalGroup_iff _ _).mpr
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [R, Matrix.mul_apply, Fin.sum_univ_two] <;>
      nlinarith only [sin_sq_add_cos_sq t]
  exact ⟨⟨R, hR⟩, rfl, rfl⟩

theorem gap_eq_arc {P Q : Axes 2} {s t : ℝ} (hP : HasDirection P s) (hQ : HasDirection Q t) :
    gap P Q = arc (s - t) := by
  have he : (P.valᵀ * Q.val) 0 0 = cos (s - t) := by
    simp only [Matrix.mul_apply, transpose_apply, Fin.sum_univ_two, hP.1, hP.2, hQ.1, hQ.2,
      cos_sub]
  rw [gap, angle, he, arc]

end Angles

/-- Up to a row swap, the magnitude matrix has cosine on the diagonal and sine
off the diagonal. Either row choice works at the tie `gap P U = π/4`. -/
theorem gap_entries (P U : Axes 2) :
    ∃ i j : Fin 2, i ≠ j ∧ |(P.valᵀ * U.val) i 0| = cos (gap P U) ∧
      |(P.valᵀ * U.val) i 1| = sin (gap P U) ∧ |(P.valᵀ * U.val) j 0| = sin (gap P U) ∧
      |(P.valᵀ * U.val) j 1| = cos (gap P U) := by
  let R := P⁻¹ * U
  have hrow := Angles.row_unit R 0
  have hoff : |R.val 1 0| = |R.val 0 1| := (sq_eq_sq_iff_abs_eq_abs _ _).mp
    (by linarith only [hrow, Angles.column_unit R 0])
  have hdiag : |R.val 1 1| = |R.val 0 0| := (sq_eq_sq_iff_abs_eq_abs _ _).mp
    (by linarith only [hrow, Angles.column_unit R 1])
  obtain ⟨hc, hs⟩ := Angles.trig_of_unit (a := |R.val 0 0|) (b := R.val 0 1)
    (by rw [sq_abs]; exact hrow)
  change cos (angle P U) = _ at hc
  change sin (angle P U) = _ at hs
  rcases le_total (angle P U) (π / 2 - angle P U) with h | h
  · rw [gap, min_eq_left h]
    exact ⟨0, 1, by decide, hc.symm, hs.symm, hoff.trans hs.symm, hdiag.trans hc.symm⟩
  · rw [gap, min_eq_right h, cos_pi_div_two_sub, sin_pi_div_two_sub]
    exact ⟨1, 0, by decide, hoff.trans hs.symm, hdiag.trans hc.symm, hc.symm, hs.symm⟩

end SharedAxes.Plane
