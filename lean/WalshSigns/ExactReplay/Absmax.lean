module

public import WalshSigns.ExactReplay.Quantization
public import WalshSigns.ExactReplay.Walsh
public import WalshSigns.Moments.Absmax
import Mathlib.Data.Rat.BigOperators
import Mathlib.Tactic

/-! At absmax the executable's total squared error agrees with that of the
real quantizer, including at ties where either nearest code has the same error. -/

public section

namespace WalshSigns.ExactReplay

private theorem peak_nonneg (y : List ℚ) : 0 ≤ peak y := by
  induction y with
  | nil => exact le_rfl
  | cons a y ih => exact ih.trans (le_max_right |a| (peak y))

private theorem cast_peak_le (y : List ℚ) (A : ℝ) (hA : 0 ≤ A) :
    (peak y : ℝ) ≤ A ↔ ∀ a ∈ y, |(a : ℝ)| ≤ A := by
  induction y with
  | nil => simp [peak, hA]
  | cons a y ih =>
    change ((max |a| (peak y) : ℚ) : ℝ) ≤ A ↔ _
    rw [Rat.cast_max, Rat.cast_abs, max_le_iff, ih]
    simp

theorem cast_peak {k : ℕ} (f : Bits k → ℚ) :
    (peak ((vertices k).map f) : ℝ) = rowPeak (fun t => (f t : ℝ)) := by
  have hb (A : ℝ) (hn : 0 ≤ A) :
      (peak ((vertices k).map f) : ℝ) ≤ A ↔ ∀ t, |(f t : ℝ)| ≤ A := by
    rw [cast_peak_le _ A hn]
    constructor
    · intro h t
      exact h (f t) (List.mem_map.mpr ⟨t, mem_vertices t, rfl⟩)
    · intro h a ha
      obtain ⟨t, _, rfl⟩ := List.mem_map.mp ha
      exact h t
  apply le_antisymm
  · exact (hb _ (rowPeak_nonneg _)).mpr (abs_le_rowPeak _)
  · apply (rowPeak_le_iff _ _).mpr
    exact (hb _ (by exact_mod_cast peak_nonneg ((vertices k).map f))).mp le_rfl

private theorem cast_scalar_error (step a : ℚ)
    (hlo : -7 ≤ round (a / step)) (hhi : round (a / step) ≤ 7) :
    (((step * (int4Code (a / step) : ℚ) - a) ^ 2 : ℚ) : ℝ) =
      (roundToGrid (step : ℝ) (a : ℝ) - (a : ℝ)) ^ 2 := by
  by_cases hstep : step = 0
  · simp [hstep, roundToGrid]
  have hd := (int4Code_nearest (a / step) (round (a / step)) hlo hhi).antisymm
    (round_le (a / step) (int4Code (a / step)))
  have hs := congrArg (fun v : ℚ => v ^ 2) hd
  simp only [sq_abs] at hs
  have hscale (z : ℤ) :
      (step * (z : ℚ) - a) ^ 2 = step ^ 2 * (a / step - (z : ℚ)) ^ 2 := by
    field_simp
    ring
  have he : (step * (int4Code (a / step) : ℚ) - a) ^ 2 =
      (step * (round (a / step) : ℚ) - a) ^ 2 := by rw [hscale, hscale, hs]
  rw [he, Rat.cast_pow, Rat.cast_sub, Rat.cast_mul, Rat.cast_intCast, roundToGrid,
    ← Rat.cast_div, Rat.round_cast]

/-- For every rational row, the computed absmax SSE equals the real paper quantizer's SSE. -/
theorem cast_absmax_error {k : ℕ} (f : Bits k → ℚ) :
    (squaredError 1 ((vertices k).map f) : ℝ) =
      energy (fun t => absmaxRound 7 (fun j => (f j : ℝ)) t - (f t : ℝ)) := by
  let step := int4Step 1 ((vertices k).map f)
  let y := fun j => (f j : ℝ)
  have hs : (step : ℝ) = rowPeak y / 7 := by simp [step, int4Step, cast_peak, y]
  have hc (j : Bits k) : -7 ≤ round (f j / step) ∧ round (f j / step) ≤ 7 := by
    have h := absmax_code_bounds 7 (by decide) y j
    change -7 ≤ round ((f j : ℝ) / (rowPeak y / 7)) ∧
      round ((f j : ℝ) / (rowPeak y / 7)) ≤ 7 at h
    simpa only [← hs, ← Rat.cast_div, Rat.round_cast] using h
  change ((((vertices k).map f).map fun a => (step * (int4Code (a / step) : ℚ) - a) ^ 2).sum : ℝ) = _
  rw [List.map_map, values_sum, Rat.cast_sum, energy]
  apply Finset.sum_congr rfl
  intro j _
  change _ = (roundToGrid (rowPeak y / 7) (f j : ℝ) - (f j : ℝ)) ^ 2
  rw [← hs]
  exact cast_scalar_error step (f j) (hc j).1 (hc j).2

end WalshSigns.ExactReplay
