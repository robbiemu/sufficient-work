module

public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr

/-!
# The simultaneous cubic remainder

Apply the Taylor estimates for log and exp in Mathlib. Summing
the logarithms before expanding the exponential keeps the error independent
of the number of coordinates.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Taylor

open Finset Real

private theorem log_step {s u : ℝ} (hs : |s| ≤ u) (hu : u ≤ 1 / 10) :
    log (1 + s) ≤ s - (1 / 2 - 2 * u) * s ^ 2 := by
  have hlt : |-s| < 1 := by rw [abs_neg]; linarith
  have he := (le_abs_self _).trans (abs_log_sub_add_sum_range_le hlt 2)
  norm_num [Finset.sum_range_succ, sub_eq_add_neg, abs_neg] at he
  rw [← sub_eq_add_neg 1 |s|] at he
  have hb : |s| ^ 3 / (1 - |s|) ≤ 2 * u * s ^ 2 := by
    rw [div_le_iff₀ (by linarith : 0 < 1 - |s|), pow_succ, sq_abs]
    have h : |s| ≤ 2 * u * (1 - |s|) := by
      nlinarith [mul_nonneg ((abs_nonneg _).trans hs) (show 0 ≤ 1 / 2 - |s| by linarith)]
    nlinarith only [mul_le_mul_of_nonneg_left h (sq_nonneg s)]
  linarith

private theorem exp_step {z : ℝ} (hz : |z| ≤ 1) :
    exp z ≤ 1 + z + z ^ 2 / 2 + |z| ^ 3 / 2 := by
  have h := (le_abs_self _).trans (Real.exp_bound hz (by decide : 0 < 3))
  norm_num [Finset.sum_range_succ, Nat.factorial] at h
  linarith [pow_nonneg (abs_nonneg z) 3]

/-- Exponentiate the additive estimate. Here u is hB and v is h² times
the squared norm of the unrounded row. -/
private theorem combine {u w v : ℝ} (hs : u ≤ 1 / 10)
    (hw : |w| ≤ u) (hv : 0 ≤ v) (hvs : v ≤ u ^ 2) :
    exp (w - (1 / 2 - 2 * u) * v) ≤
      1 + w + (w ^ 2 - v) / 2 + 10 * u ^ 3 := by
  have hu : 0 ≤ u := (abs_nonneg _).trans hw
  let b := (1 / 2 - 2 * u) * v
  have hbp : 0 ≤ b := mul_nonneg (by linarith) hv
  have hb : b ≤ u ^ 2 := by
    dsimp [b]
    nlinarith [mul_nonneg hu hv]
  have hz : |w - b| ≤ 2 * u := by
    apply (abs_sub _ _).trans
    rw [abs_of_nonneg hbp]
    nlinarith
  have hexp := exp_step (hz.trans (by linarith))
  have hpow : |w - b| ^ 3 ≤ (2 * u) ^ 3 := by gcongr
  have hcross : (w - b) ^ 2 - w ^ 2 ≤ 3 * u ^ 3 := by
    have h1 : |(w - b) + w| ≤ 3 * u := (abs_add_le _ _).trans (by linarith)
    have h2 := mul_le_mul h1 hb hbp (show 0 ≤ 3 * u by positivity)
    nlinarith only [h2, mul_le_mul_of_nonneg_right (neg_le_abs ((w - b) + w)) hbp]
  have hshift : v / 2 - b ≤ 2 * u ^ 3 := by
    dsimp [b]
    nlinarith only [mul_le_mul_of_nonneg_left hvs hu]
  change exp (w - b) ≤ _
  linarith only [hexp, hpow, hcross, hshift, pow_nonneg hu 3]

theorem product_le {ι : Type} [Fintype ι] (t : ι → ℝ) {B h x : ℝ}
    (hB : 0 < B) (hh : 0 < h) (hsmall : h * B ≤ 1 / 10) (hx : |x| = h)
    (ht : |∑ j, t j| ≤ B) (hv : ∑ j, (t j) ^ 2 ≤ B ^ 2) :
    ∏ j, (1 + x * t j) ≤ 1 + x * (∑ j, t j) +
      1 / 2 * h ^ 2 * ((∑ j, t j) ^ 2 - ∑ j, (t j) ^ 2) + 10 * h ^ 3 * B ^ 3 := by
  have hx2 : x ^ 2 = h ^ 2 := by rw [← sq_abs, hx]
  have hs (j : ι) : |x * t j| ≤ h * B := by
    have hj := (Finset.single_le_sum (f := fun i => t i ^ 2)
      (fun _ _ => sq_nonneg _) (Finset.mem_univ j)).trans hv
    rw [abs_mul, hx]
    exact mul_le_mul_of_nonneg_left (by nlinarith [sq_abs (t j)]) hh.le
  have hp (j : ι) : 0 < 1 + x * t j := by linarith [hs j, neg_le_abs (x * t j)]
  have hlog : log (∏ j, (1 + x * t j)) ≤
      x * (∑ j, t j) - (1 / 2 - 2 * (h * B)) * (h ^ 2 * ∑ j, t j ^ 2) := by
    rw [Real.log_prod (fun j _ => (hp j).ne')]
    have hsum := Finset.sum_le_sum (s := Finset.univ) (fun j _ => log_step (hs j) hsmall)
    simp only [Finset.sum_sub_distrib, mul_pow, hx2, ← Finset.mul_sum] at hsum
    exact hsum
  have hw : |x * ∑ j, t j| ≤ h * B := by
    rw [abs_mul, hx]
    exact mul_le_mul_of_nonneg_left ht hh.le
  have hv' : h ^ 2 * ∑ j, t j ^ 2 ≤ (h * B) ^ 2 := by
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_left hv (sq_nonneg _)
  have hexp := Real.exp_le_exp.mpr hlog
  rw [Real.exp_log (Finset.prod_pos (fun j _ => hp j))] at hexp
  refine (hexp.trans (combine hsmall hw (by positivity) hv')).trans_eq ?_
  rw [mul_pow x, hx2]
  ring

end WalshSigns.Scan.Taylor
