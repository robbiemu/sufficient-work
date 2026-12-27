module

public import ProbeLimits.Coverage.Geometry.Centering

/-! Rational angle bounds for the balanced sign layer and its two neighboring
layers. The positive fifth coordinate makes both centered cosines defined. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage.Geometry

open Finset Neighbors FullPanels
open scoped InnerProductSpace

def frontSq (u : Five) := u 0^2 + u 1^2 + u 2^2
def frontDot (u v : Five) := u 0*v 0 + u 1*v 1 + u 2*v 2

private theorem front_sq_bound {u : Five} (h : front u < 15/1000000) :
    frontSq u ≤ (15/1000000)^2 := by
  have hn : 0 ≤ front u := by unfold front; positivity
  refine le_trans ?_ ((sq_le_sq₀ hn (by norm_num)).mpr h.le)
  unfold frontSq front
  nlinarith only [sq_abs (u 0), sq_abs (u 1), sq_abs (u 2),
    mul_nonneg (abs_nonneg (u 0)) (abs_nonneg (u 1)),
    mul_nonneg (abs_nonneg (u 0)) (abs_nonneg (u 2)),
    mul_nonneg (abs_nonneg (u 1)) (abs_nonneg (u 2))]

private theorem front_dot_bound (s : Signs) :
    |frontDot (leftCenter s) (rightCenter s)| ≤ (15/1000000)^2 := by
  let u := leftCenter s
  let v := rightCenter s
  have hu : frontSq u ≤ (15/1000000)^2 := front_sq_bound (front_left s)
  have hv : frontSq v ≤ (15/1000000)^2 := front_sq_bound (front_right s)
  change |frontDot u v| ≤ _
  unfold frontDot
  unfold frontSq at hu hv
  apply abs_le.mpr
  constructor
  · linarith only [hu, hv, sq_nonneg (u 0 + v 0), sq_nonneg (u 1 + v 1), sq_nonneg (u 2 + v 2)]
  · linarith only [hu, hv, sq_nonneg (u 0 - v 0), sq_nonneg (u 1 - v 1), sq_nonneg (u 2 - v 2)]

private theorem norm_parts (u : Five) : ‖u‖^2 = frontSq u + u 3^2 + u 4^2 :=
  norm_five_sq u

private theorem dot_parts (u v : Five) :
    ⟪u,v⟫_ℝ = frontDot u v + u 3*v 3 + u 4*v 4 :=
  inner_five u v

private theorem abs_coord_le (u : Five) (j : Fin 5) : |u j| ≤ ‖u‖ := by
  simpa only [Real.norm_eq_abs] using PiLp.norm_apply_le u j

theorem norm_lower (s : Signs) : 1/100 ≤ ‖leftCenter s‖ ∧ 100 + 1/100 ≤ ‖rightCenter s‖ := by
  constructor
  · calc
      _ = |leftCenter s 4| := by rw [fifth_left]; norm_num
      _ ≤ _ := abs_coord_le _ _
  · calc
      _ = |rightCenter s 4| := by rw [fifth_right]; norm_num
      _ ≤ _ := abs_coord_le _ _

theorem center_norm_pos (s : Signs) : 0 < ‖leftCenter s‖ ∧ 0 < ‖rightCenter s‖ := by
  obtain ⟨hu, hv⟩ := norm_lower s
  constructor <;> linarith

private theorem fourth_bound (s : Signs) {r : ℝ} (hs : |shift s| ≤ r) :
    |rightCenter s 3| ≤ r + 4/3 := by
  have hr := abs_le.mp hs
  have hi := abs_le.mp (abs_sigma s (.inl 15)).le
  have ho := abs_le.mp (abs_sigma s (.inr 0)).le
  rw [fourth_right]
  apply abs_le.mpr
  constructor <;> linarith

theorem balanced_shift {s : Signs} (h : s ∈ layer 32) : shift s = 0 := by
  norm_num [shift, mem_layer.mp h]

theorem adjacent_shift {s : Signs} (h : s ∈ adjacent) : |shift s| = 1/2 := by
  rcases mem_adjacent.mp h with hc | hc <;> norm_num [shift, hc]

/-- On a balanced signing the fourth projected-update coordinate cancels exactly. -/
theorem balanced_cosine (s : Signs) (h : s ∈ layer 32) :
    (999 : ℝ)/1000 < cosine (leftCenter s) (rightCenter s) := by
  have hs := balanced_shift h
  have lu : ‖leftCenter s‖ ≤ 10001/1000000 := by
    apply (sq_le_sq₀ (norm_nonneg _) (by norm_num)).mp
    rw [norm_parts, fourth_left, hs, fifth_left]
    linarith only [front_sq_bound (front_left s)]
  have fourth : |rightCenter s 3| ≤ 4/3 := by
    simpa using fourth_bound s (r := 0) (by simp [hs])
  have fourthSq := (sq_le_sq₀ (abs_nonneg _) (by norm_num)).mpr fourth
  rw [sq_abs] at fourthSq
  have rv : ‖rightCenter s‖ ≤ 5001/50 := by
    apply (sq_le_sq₀ (norm_nonneg _) (by norm_num)).mp
    rw [norm_parts, fifth_right]
    linarith only [front_sq_bound (front_right s), fourthSq]
  have dot : 1 ≤ ⟪leftCenter s, rightCenter s⟫_ℝ := by
    rw [dot_parts, fourth_left, hs, zero_mul, add_zero, fifth_left, fifth_right]
    linarith only [(abs_le.mp (front_dot_bound s)).1]
  obtain ⟨upos, vpos⟩ := center_norm_pos s
  apply (lt_div_iff₀ (mul_pos upos vpos)).mpr
  calc
    _ ≤ (999/1000 : ℝ) * ((10001/1000000) * (5001/50)) := by
      apply mul_le_mul_of_nonneg_left _ (by norm_num)
      exact mul_le_mul lu rv vpos.le (by norm_num)
    _ < 1 := by norm_num
    _ ≤ _ := dot

/-- A one-flip neighbor has a half-unit fourth coordinate in the projected update,
while the full update has a fifth coordinate exceeding 100. -/
theorem adjacent_cosine (s : Signs) (h : s ∈ adjacent) :
    |cosine (leftCenter s) (rightCenter s)| < 1/25 := by
  have hs := adjacent_shift h
  have fourth : |rightCenter s 3| ≤ 11/6 := by
    linarith only [fourth_bound s hs.le]
  have prod : |leftCenter s 3 * rightCenter s 3| ≤ (1/2) * (11/6) := by
    rw [abs_mul, fourth_left, hs]
    exact mul_le_mul_of_nonneg_left fourth (by norm_num)
  have dot : |⟪leftCenter s, rightCenter s⟫_ℝ| < 2 := by
    rw [dot_parts, fifth_left, fifth_right]
    obtain ⟨flo, fhi⟩ := abs_le.mp (front_dot_bound s)
    obtain ⟨plo, phi⟩ := abs_le.mp prod
    apply abs_lt.mpr
    constructor <;> linarith
  have lu : 1/2 ≤ ‖leftCenter s‖ := by
    calc
      _ = |leftCenter s 3| := by rw [fourth_left, hs]
      _ ≤ _ := abs_coord_le _ _
  have den : 50 ≤ ‖leftCenter s‖ * ‖rightCenter s‖ := by
    calc
      50 ≤ (1/2 : ℝ) * (100 + 1/100) := by norm_num
      _ ≤ _ := mul_le_mul lu (norm_lower s).2 (by norm_num) (norm_nonneg _)
  have pos : 0 < ‖leftCenter s‖ * ‖rightCenter s‖ := by linarith
  rw [cosine, abs_div, abs_of_pos pos]
  apply (div_lt_iff₀ pos).mpr
  linarith

end ProbeLimits.Coverage.Geometry
