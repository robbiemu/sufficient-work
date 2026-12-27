module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Algebra.Order.ToIntervalMod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Short arcs between directions modulo quarter turns. A signed representative
in `[-π/4, π/4]` gives both the triangle inequality and the intermediate axes. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane.Angles

open Real

/-- Interchanging the two perpendicular lines replaces an angle by its complement. -/
def arc (t : ℝ) : ℝ := min (arccos |cos t|) (π / 2 - arccos |cos t|)

theorem fold_mem {a : ℝ} (ha : a ∈ Set.Icc 0 (π / 2)) :
    min a (π / 2 - a) ∈ Set.Icc 0 (π / 4) := by
  refine ⟨le_min ha.1 (sub_nonneg.mpr ha.2), ?_⟩
  rcases le_total a (π / 4) with h | h
  · exact (min_le_left _ _).trans h
  · exact (min_le_right _ _).trans (by linarith)

private theorem arc_periodic : Function.Periodic arc (π / 2) := by
  intro t
  have hc : arccos |cos t| ≤ π / 2 := arccos_le_pi_div_two.mpr (abs_nonneg _)
  have hs : arccos |sin t| = π / 2 - arccos |cos t| := by
    apply arccos_eq_of_eq_cos (sub_nonneg.mpr hc) (by linarith [arccos_nonneg |cos t|, pi_pos])
    rw [cos_pi_div_two_sub, sin_arccos, sq_abs, abs_sin_eq_sqrt_one_sub_cos_sq]
  simp only [arc, cos_add_pi_div_two, abs_neg, hs, sub_sub_cancel, min_comm]

private theorem arc_of_short {t : ℝ} (ht : |t| ≤ π / 4) : arc t = |t| := by
  have hc : 0 ≤ cos |t| := cos_nonneg_of_mem_Icc
    ⟨by linarith [abs_nonneg t, pi_pos], by linarith [pi_pos]⟩
  have he : arccos |cos t| = |t| := by
    rw [← cos_abs t, abs_of_nonneg hc, arccos_cos (abs_nonneg t) (by linarith [pi_pos])]
  rw [arc, he, min_eq_left (by linarith)]

private theorem arc_le_abs (t : ℝ) : arc t ≤ |t| := by
  rcases le_total |t| (π / 4) with ht | ht
  · exact (arc_of_short ht).le
  · exact (fold_mem ⟨arccos_nonneg _, arccos_le_pi_div_two.mpr (abs_nonneg _)⟩).2.trans ht

private theorem short_representative (t : ℝ) :
    ∃ k : ℤ, |t - k * (π / 2)| ≤ π / 4 := by
  obtain ⟨k, hk, _⟩ := existsUnique_sub_zsmul_mem_Ioc pi_div_two_pos t (-(π / 4))
  rw [Set.mem_Ioc, zsmul_eq_mul] at hk
  exact ⟨k, abs_le.mpr ⟨hk.1.le, by linarith [hk.2]⟩⟩

/-- Add shortest signed representatives, then use the triangle inequality on the line. -/
theorem arc_add (t s : ℝ) : arc (t + s) ≤ arc t + arc s := by
  obtain ⟨i, hi⟩ := short_representative t
  obtain ⟨j, hj⟩ := short_representative s
  let r := t - i * (π / 2)
  let q := s - j * (π / 2)
  have he : r + q = t + s - (i + j : ℤ) * (π / 2) := by dsimp [r, q]; push_cast; ring
  calc
    arc (t + s) = arc (r + q) := by rw [he, arc_periodic.sub_int_mul_eq]
    _ ≤ |r| + |q| := (arc_le_abs _).trans (abs_add_le _ _)
    _ = arc t + arc s := by
      dsimp [r, q]
      rw [← arc_of_short hi, ← arc_of_short hj, arc_periodic.sub_int_mul_eq,
        arc_periodic.sub_int_mul_eq]

private theorem split_abs (r : ℝ) {x : ℝ} (hx : x ∈ Set.Icc 0 |r|) :
    ∃ y : ℝ, |y| = x ∧ |y - r| = |r| - x := by
  rcases le_total 0 r with hr | hr
  · have hx' : x ≤ r := hx.2.trans_eq (abs_of_nonneg hr)
    refine ⟨x, abs_of_nonneg hx.1, ?_⟩
    rw [abs_of_nonpos (sub_nonpos.mpr hx'), abs_of_nonneg hr, neg_sub]
  · have hx' : x ≤ -r := hx.2.trans_eq (abs_of_nonpos hr)
    refine ⟨-x, (abs_neg _).trans (abs_of_nonneg hx.1), ?_⟩
    rw [abs_of_nonneg (by linarith : 0 ≤ -x - r), abs_of_nonpos hr]
    ring

/-- Starting at `v`, walk a signed distance `x` along a shortest arc towards `u`. -/
theorem arc_split (u v : ℝ) {x : ℝ} (hx : x ∈ Set.Icc 0 (arc (u - v))) :
    ∃ p : ℝ, arc (p - u) = arc (u - v) - x ∧ arc (p - v) = x := by
  obtain ⟨k, hk⟩ := short_representative (u - v)
  let r := u - v - k * (π / 2)
  have hr : arc (u - v) = |r| := (arc_periodic.sub_int_mul_eq k).symm.trans (arc_of_short hk)
  obtain ⟨y, hy, hy'⟩ := split_abs r (hr ▸ hx)
  refine ⟨v + y, ?_, ?_⟩
  · calc
      arc (v + y - u) = arc (y - r - k * (π / 2)) := by congr 1; dsimp [r]; ring
      _ = arc (y - r) := arc_periodic.sub_int_mul_eq k
      _ = |y - r| := arc_of_short (by rw [hy']; exact (sub_le_self _ hx.1).trans hk)
      _ = arc (u - v) - x := by rw [hy', hr]
  · rw [add_sub_cancel_left, arc_of_short, hy]
    rw [hy]
    exact (hx.2.trans_eq hr).trans hk

end SharedAxes.Plane.Angles
