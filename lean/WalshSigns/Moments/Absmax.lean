module

public import WalshSigns.MomentBounds
public import Mathlib.Algebra.Order.Round
import Mathlib.Data.Finset.CastCard
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # Symmetric absmax rounding

A row of peak `M` has step `M / q`. Rounding to the nearest integer after
division by this step gives a code between `-q` and `q`; multiplying by
the step reconstructs the corresponding real grid point.
-/

public section

namespace WalshSigns

variable {T : Type*} [Fintype T] [Nonempty T]

/-- Nearest grid point, with halfway cases rounded towards positive infinity. -/
@[expose] noncomputable def roundToGrid (step x : ℝ) : ℝ := step * (round (x / step) : ℝ)

/-- Real reconstruction from the integer code of a symmetric absmax quantizer. -/
@[expose] noncomputable def absmaxRound (q : ℕ) (y : T → ℝ) (t : T) : ℝ :=
  roundToGrid (rowPeak y / q) (y t)

theorem roundToGrid_exact (step : ℝ) (n : ℤ) :
    roundToGrid step (step * n) = step * n := by
  by_cases h : step = 0
  · simp [h, roundToGrid]
  · simp [roundToGrid, mul_div_cancel_left₀ _ h]

/-- Zero is a candidate code and every input is within half a step of the
nearest code. -/
theorem roundToGrid_error_le {step : ℝ} (hstep : 0 < step) (x : ℝ) :
    |roundToGrid step x - x| ≤ min |x| (step / 2) := by
  have herr : |roundToGrid step x - x| = step * |x / step - (round (x / step) : ℝ)| := by
    calc
      |roundToGrid step x - x| = |step * ((round (x / step) : ℝ) - x / step)| := by
        rw [mul_sub, mul_div_cancel₀ _ hstep.ne']
        rfl
      _ = _ := by rw [abs_mul, abs_of_pos hstep, abs_sub_comm]
  rw [herr, le_min_iff]
  constructor
  · have hz := mul_le_mul_of_nonneg_left (round_le (x / step) 0) hstep.le
    simpa [abs_div, abs_of_pos hstep, mul_div_cancel₀ _ hstep.ne'] using hz
  · simpa [div_eq_mul_inv] using mul_le_mul_of_nonneg_left (abs_sub_round (x / step)) hstep.le

/-- The unclamped nearest integer lies in the advertised finite codebook. -/
theorem absmax_code_bounds (q : ℕ) (hq : 0 < q) (y : T → ℝ) (t : T) :
    -(q : ℤ) ≤ round (y t / (rowPeak y / q)) ∧
      round (y t / (rowPeak y / q)) ≤ (q : ℤ) := by
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  rcases (rowPeak_nonneg y).eq_or_lt with hM | hM
  · simp [← hM]
  have hs : 0 < rowPeak y / q := div_pos hM hq'
  have hgrid : rowPeak y / q * (q : ℝ) = rowPeak y := div_mul_cancel₀ _ hq'.ne'
  have hr : |y t / (rowPeak y / q)| ≤ (q : ℝ) := by
    rw [abs_div, abs_of_pos hs, div_le_iff₀ hs, mul_comm, hgrid]
    exact abs_le_rowPeak y t
  have hmono : Monotone (round : ℝ → ℤ) := fun a b h => by
    rw [round_eq, round_eq]
    exact Int.floor_mono (by linarith)
  have hr' := abs_le.mp hr
  constructor
  · rw [← round_intCast (α := ℝ) (-(q : ℤ))]
    exact hmono (by simpa only [Int.cast_neg, Int.cast_natCast] using hr'.1)
  · simpa using hmono hr'.2

/-- A peak coordinate is represented exactly by an endpoint code. -/
theorem absmaxRound_peak (q : ℕ) (hq : 0 < q) (y : T → ℝ) (t : T)
    (ht : |y t| = rowPeak y) : absmaxRound q y t = y t := by
  have hq' : (q : ℝ) ≠ 0 := by exact_mod_cast hq.ne'
  let step := rowPeak y / q
  have hg : step * (q : ℝ) = rowPeak y := div_mul_cancel₀ _ hq'
  change roundToGrid step (y t) = y t
  rcases le_total 0 (y t) with ht' | ht'
  · rw [abs_of_nonneg ht'] at ht
    rw [ht, ← hg]
    exact roundToGrid_exact step (q : ℤ)
  · rw [abs_of_nonpos ht'] at ht
    have heq : y t = step * (-(q : ℤ) : ℤ) := by push_cast; rw [mul_neg, hg]; linarith
    rw [heq]
    exact roundToGrid_exact step _

/-- The squared error is bounded both by input energy and by one half-step
error for each of the `d - 1` coordinates other than a peak. -/
theorem absmax_error_le (q : ℕ) (hq : 0 < q) (y : T → ℝ) :
    ∑ t, (absmaxRound q y t - y t) ^ 2 ≤
      min (∑ t, y t ^ 2) (((Fintype.card T : ℝ) - 1) * (rowPeak y / (2 * q)) ^ 2) := by
  classical
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have herr (t : T) : |absmaxRound q y t - y t| ≤ min |y t| (rowPeak y / (2 * q)) := by
    rcases (rowPeak_nonneg y).eq_or_lt with hM | hM
    · have ht : |y t| = 0 := le_antisymm ((abs_le_rowPeak y t).trans_eq hM.symm) (abs_nonneg _)
      simp [absmaxRound, roundToGrid, ← hM, abs_eq_zero.mp ht]
    · simpa only [absmaxRound, div_div, mul_comm (q : ℝ) 2] using
        roundToGrid_error_le (div_pos hM hq') (y t)
  apply le_min
  · apply Finset.sum_le_sum
    intro t _
    simpa only [sq_abs] using
      pow_le_pow_left₀ (abs_nonneg _) ((herr t).trans (min_le_left _ _)) 2
  · obtain ⟨t, ht⟩ := exists_abs_eq_rowPeak y
    let e (j : T) := (absmaxRound q y j - y j) ^ 2
    have het : e t = 0 := by simp [e, absmaxRound_peak q hq y t ht]
    calc
      ∑ j, e j = ∑ j ∈ Finset.univ.erase t, e j := by
        rw [← Finset.sum_erase_add _ _ (Finset.mem_univ t), het, add_zero]
      _ ≤ ∑ _j ∈ Finset.univ.erase t, (rowPeak y / (2 * q)) ^ 2 := by
        apply Finset.sum_le_sum
        intro j _
        simpa only [e, sq_abs] using
          pow_le_pow_left₀ (abs_nonneg _) ((herr j).trans (min_le_right _ _)) 2
      _ = _ := by
        rw [Finset.sum_const, nsmul_eq_mul, Finset.cast_card_erase_of_mem (Finset.mem_univ t),
          Finset.card_univ]

/-- Peak divided by RMS, squared. Division in `ℝ` assigns zero to a zero row. -/
@[expose] noncomputable def squaredCrest (y : T → ℝ) : ℝ :=
  (Fintype.card T : ℝ) * rowPeak y ^ 2 / (∑ t, y t ^ 2)

/-- Row reconstruction error relative to its energy, in terms of its squared
peak-to-RMS ratio. -/
theorem absmax_relative_error_le (q : ℕ) (hq : 0 < q) (y : T → ℝ)
    (hE : 0 < ∑ t, y t ^ 2) :
    (∑ t, (absmaxRound q y t - y t) ^ 2) / (∑ t, y t ^ 2) ≤
      min 1 (((Fintype.card T : ℝ) - 1) * squaredCrest y /
        (4 * (Fintype.card T : ℝ) * (q : ℝ) ^ 2)) := by
  have hd : (0 : ℝ) < Fintype.card T := by exact_mod_cast (Fintype.card_pos (α := T))
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have h := absmax_error_le q hq y
  apply le_min
  · exact (div_le_one hE).mpr (h.trans (min_le_left _ _))
  · apply (div_le_iff₀ hE).mpr
    calc
      _ ≤ ((Fintype.card T : ℝ) - 1) * (rowPeak y / (2 * q)) ^ 2 := h.trans (min_le_right _ _)
      _ = _ := by
        unfold squaredCrest
        field_simp
        ring

end WalshSigns
