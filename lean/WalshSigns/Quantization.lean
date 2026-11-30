module

public import WalshSigns.Moments.Absmax
public import WalshSigns.Moments.Weighted
public import WalshSigns.Walsh
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Walsh reconstruction error under symmetric absmax rounding -/

public section

namespace WalshSigns

variable {T : Type*} [Fintype T] [Nonempty T]

/-- Total reconstruction error relative to the bank energy for the
energy-weighted run. Here `z` are the normalized, unscaled Walsh coefficients
and `y` are the rescaled transform outputs. Individual rows may be zero. -/
theorem absmax_bank_relative_error_le_of_moment {I : Type*} [Fintype I]
    (q : ℕ) (hq : 0 < q) (e : I → ℝ) (y z : I → T → ℝ)
    (henergy : ∀ i, ∑ t, y i t ^ 2 = e i) (hE : 0 < ∑ i, e i)
    (hscale : ∀ i t, y i t = (Real.sqrt (e i) / Real.sqrt (Fintype.card T)) * z i t)
    (h : ∑ i, (e i / ∑ r, e r) *
        avg (fun t => Real.cosh (crestTemperature 1 (Fintype.card T) * z i t)) ≤
      Real.exp (crestTemperature 1 (Fintype.card T) ^ 2 / 2)) :
    (∑ i, ∑ t, (absmaxRound q (y i) t - y i t) ^ 2) / (∑ i, e i) ≤
      min 1 (((Fintype.card T : ℝ) - 1) * (2 * Real.log (2 * (Fintype.card T : ℝ))) /
        (4 * (Fintype.card T : ℝ) * (q : ℝ) ^ 2)) := by
  let D : ℝ := Fintype.card T
  let E := ∑ i, e i
  let p (i : I) := e i / E
  let c := (D - 1) / (4 * D * (q : ℝ) ^ 2)
  let err (i : I) := ∑ t, (absmaxRound q (y i) t - y i t) ^ 2
  have hD : 1 ≤ D := by
    change (1 : ℝ) ≤ Fintype.card T
    exact_mod_cast (Fintype.card_pos (α := T))
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have he (i : I) : 0 ≤ e i := (henergy i) ▸ Finset.sum_nonneg (fun t _ => sq_nonneg (y i t))
  have hp (i : I) : 0 ≤ p i := div_nonneg (he i) hE.le
  have hsum : ∑ i, p i = 1 := by
    change (∑ i, e i / E) = 1
    rw [← Finset.sum_div]
    exact div_self hE.ne'
  have hc : 0 ≤ c := div_nonneg (sub_nonneg.mpr hD) (by dsimp [D]; positivity)
  have hpeak (i : I) : rowPeak (y i) ^ 2 = e i / D * rowPeak (z i) ^ 2 := by
    rw [show y i = fun t => (Real.sqrt (e i) / Real.sqrt D) * z i t from funext (hscale i),
      rowPeak_const_mul, mul_pow, sq_abs, div_pow, Real.sq_sqrt (he i),
      Real.sq_sqrt (zero_le_one.trans hD)]
  have herr (i : I) : err i ≤ c * (e i * rowPeak (z i) ^ 2) := by
    calc
      err i ≤ (D - 1) * (rowPeak (y i) / (2 * q)) ^ 2 :=
        (absmax_error_le q hq (y i)).trans (min_le_right _ _)
      _ = _ := by
        rw [div_pow, hpeak i]
        dsimp [c]
        ring
  have hweighted : ∑ i, p i * rowPeak (z i) ^ 2 ≤ 2 * Real.log (2 * D) :=
    weighted_rowPeak_sq_le_of_moment z p hp hsum h
  apply le_min
  · apply (div_le_one hE).mpr
    apply Finset.sum_le_sum
    intro i _
    exact ((absmax_error_le q hq (y i)).trans (min_le_left _ _)).trans_eq (henergy i)
  · calc
      (∑ i, err i) / E ≤ (∑ i, c * (e i * rowPeak (z i) ^ 2)) / E :=
        div_le_div_of_nonneg_right (Finset.sum_le_sum fun i _ => herr i) hE.le
      _ = c * (∑ i, p i * rowPeak (z i) ^ 2) := by
        rw [Finset.sum_div, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by dsimp [p]; ring
      _ ≤ c * (2 * Real.log (2 * D)) := mul_le_mul_of_nonneg_left hweighted hc
      _ = _ := by dsimp [c, D]; ring

/-- The root peak is the output peak-to-RMS ratio, including on a zero row. -/
theorem squaredCrest_normalizedWalsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) :
    squaredCrest (normalizedWalsh s x) = rowPeak (signedWalsh s (normalizedRow x)) ^ 2 := by
  rw [squaredCrest, show ∑ t, normalizedWalsh s x t ^ 2 = energy x from energy_normalizedWalsh s x]
  by_cases he : energy x = 0
  · have hz : signedWalsh s (normalizedRow x) = 0 := by
      funext t
      simp [signedWalsh, normalizedRow, he]
    simp [he, hz]
  · have hd : 0 < (Fintype.card (Bits k) : ℝ) := by exact_mod_cast (Fintype.card_pos (α := Bits k))
    rw [show normalizedWalsh s x = fun t =>
      (Real.sqrt (energy x) / Real.sqrt (Fintype.card (Bits k))) * signedWalsh s (normalizedRow x) t
      from funext (normalizedWalsh_eq_scaled_root s x), rowPeak_const_mul, mul_pow, sq_abs, div_pow,
      Real.sq_sqrt (energy_nonneg x), Real.sq_sqrt hd.le]
    field_simp

/-- The manuscript's rowwise relative reconstruction bound for the transformed
input and its signed, normalized Walsh spectrum. -/
theorem absmax_walsh_relative_error_le {k : ℕ} (q : ℕ) (hq : 0 < q) (s : Bits k → ZMod 2)
    (x : Bits k → ℝ) (hx : x ≠ 0) :
    energy (fun t => absmaxRound q (normalizedWalsh s x) t - normalizedWalsh s x t) / energy x ≤
      min 1 (((2 : ℝ) ^ k - 1) * rowPeak (signedWalsh s (normalizedRow x)) ^ 2 /
        (4 * (2 : ℝ) ^ k * (q : ℝ) ^ 2)) := by
  have hE : 0 < energy (normalizedWalsh s x) := by
    rw [energy_normalizedWalsh]
    exact lt_of_le_of_ne (energy_nonneg x) (Ne.symm (fun h => hx ((energy_eq_zero_iff _).mp h)))
  have hr := absmax_relative_error_le q hq (normalizedWalsh s x) hE
  change energy (fun t => absmaxRound q (normalizedWalsh s x) t - normalizedWalsh s x t) /
    energy (normalizedWalsh s x) ≤ _ at hr
  simpa only [energy_normalizedWalsh, squaredCrest_normalizedWalsh, cardBits, Nat.cast_pow,
    Nat.cast_ofNat] using hr

/-- The energy-weighted potential supplied by the selector gives an aggregate
absmax error bound relative to the original bank's total energy. -/
theorem absmax_walsh_bank_relative_error_le {I : Type*} [Fintype I] {k : ℕ}
    (q : ℕ) (hq : 0 < q) (s : Bits k → ZMod 2) (x : I → Bits k → ℝ)
    (hE : 0 < ∑ i, energy (x i))
    (h : ∑ i, (energy (x i) / ∑ r, energy (x r)) *
        avg (fun t => Real.cosh (crestTemperature 1 (2 ^ k) * signedWalsh s (normalizedRow (x i)) t)) ≤
      Real.exp (crestTemperature 1 (2 ^ k) ^ 2 / 2)) :
    (∑ i, energy (fun t => absmaxRound q (normalizedWalsh s (x i)) t - normalizedWalsh s (x i) t)) /
      (∑ i, energy (x i)) ≤
        min 1 (((2 : ℝ) ^ k - 1) * (2 * Real.log (2 * (2 : ℝ) ^ k)) /
          (4 * (2 : ℝ) ^ k * (q : ℝ) ^ 2)) := by
  simpa only [energy, cardBits, Nat.cast_pow, Nat.cast_ofNat] using
    absmax_bank_relative_error_le_of_moment q hq (fun i => energy (x i))
      (fun i => normalizedWalsh s (x i)) (fun i => signedWalsh s (normalizedRow (x i)))
      (fun i => energy_normalizedWalsh s (x i)) hE (fun i => normalizedWalsh_eq_scaled_root s (x i))
      (by simpa only [cardBits] using h)

end WalshSigns
