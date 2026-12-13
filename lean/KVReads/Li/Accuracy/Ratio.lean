module

public import KVReads.Li.Accuracy.Loss
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith

/-!
# From the two inequalities in (5) to actual FP32 words

This step is pointwise in the returned hit set. Write `x` for the exact HT
coefficients and `b` for the coefficients used by the rational reductions.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedWords

variable {ι : Type*} [Fintype ι] [Nonempty ι] {w x b : ι → ℝ}

/-- Subtract the loss in the numerator and restore the corresponding mass
times the original mean. -/
private theorem residual_change (hw : ∀ i, 0 < w i) (v : ι → Output)
    (he : ∀ i, 0 ≤ x i - b i) (hew : ∀ i, x i - b i ≤ w i)
    (hloss : ∑ i, (x i - b i) ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i) :
    ‖residual w v b‖ ≤ ‖residual w v x‖ +
      (1 / 1024 + (1 / 1024)^2) * (∑ i, w i) * rms w v := by
  let e (i : ι) := x i - b i
  have hid : residual w v b = residual w v x - (∑ i, e i • v i) +
      (∑ i, e i) • mean w v := by
    simp only [residual, e, sub_smul, Finset.sum_sub_distrib]
    abel
  have hmean : ‖(∑ i, e i) • mean w v‖ ≤ (1 / 1024 : ℝ)^2 * (∑ i, w i) * rms w v := by
    have hs : 0 ≤ ∑ i, e i := Finset.sum_nonneg fun i _ => he i
    rw [norm_smul, Real.norm_of_nonneg hs]
    exact (mul_le_mul_of_nonneg_left (mean_norm_le hw v) hs).trans
      (mul_le_mul_of_nonneg_right hloss (rms_nonneg _ _))
  rw [hid]
  refine (norm_add_le _ _).trans ?_
  have hn := (norm_sub_le (residual w v x) (∑ i, e i • v i)).trans
    (add_le_add le_rfl (numerator_loss hw v he hew hloss))
  exact (add_le_add hn hmean).trans_eq (by ring)

/-- The perturbed denominator remains positive. On (5) the unrounded ratio
therefore differs from the dense mean by at most one fiftieth of the RMS. -/
theorem ratio_bound (hw : ∀ i, 0 < w i) (v : ι → Output) (hg : Good w v x)
    (he : ∀ i, 0 ≤ x i - b i) (hew : ∀ i, x i - b i ≤ w i)
    (hloss : ∑ i, (x i - b i) ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i) :
    0 < ∑ i, b i ∧ ‖mean b v - mean w v‖ ≤ rms w v / 50 := by
  have hD := total_pos hw
  have hM := rms_nonneg w v
  have hden : (3 / 4 - (1 / 1024 : ℝ)^2) * (∑ i, w i) ≤ ∑ i, b i := by
    rw [Finset.sum_sub_distrib] at hloss
    linarith only [hg.1, hloss]
  have hb := (mul_pos (by norm_num) hD).trans_le hden
  refine ⟨hb, le_of_mul_le_mul_left ?_ hb⟩
  calc
    _ = ‖residual w v b‖ := by
      rw [← Real.norm_of_nonneg hb.le, ← norm_smul, smul_sub,
        total_smul_mean hb.ne', residual]
    _ ≤ ‖residual w v x‖ + (1 / 1024 + (1 / 1024)^2) * (∑ i, w i) * rms w v :=
      residual_change hw v he hew hloss
    _ ≤ _ := by
      linarith only [hg.2, mul_nonneg hD.le hM, mul_le_mul_of_nonneg_right hden hM]

variable [DecidableEq ι]

/-- Zero RMS gives exact zero output on every tape, even with no sampled
rows and a zero rational denominator. -/
theorem emit_zero_rms (hw : ∀ i, 0 < w i) (R hit : Finset ι) (τ : ℚ) (a : ι → ℚ)
    (v : ι → Fin 128 → FiniteBF16) (hM : rms w (values v) = 0) :
    decoded (emit R hit τ a v) = mean w (values v) := by
  have hz := values_zero hw (values v) hM
  have hy : ‖ratVector (sparseMean R hit τ a v) - mean w (values v)‖ ≤ rms w (values v) / 50 := by
    rw [sparseMean_cast, hM]
    simp [mean, hz]
  have h := sparse_word_bound hw v _ hy
  rw [hM, zero_div, norm_le_zero_iff, sub_eq_zero] at h
  exact h

/-- Apply the BF16-aware rounding theorem to the very rational ratio used by
`emit`. No assumption about the largest FP32 exponent of the ratio is needed. -/
theorem emit_of_good (hw : ∀ i, 0 < w i) {R hit : Finset ι} (hd : ∀ i ∈ hit, i ∉ R)
    (τ : ℚ) (a : ι → ℚ) (ha : ∀ i, 0 ≤ a i) (haw : ∀ i, (a i : ℝ) ≤ w i)
    (hloss : ∑ i, (w i - (a i : ℝ)) ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i)
    (v : ι → Fin 128 → FiniteBF16) (hg : Good w (values v) (coefficients R hit (τ : ℝ) w)) :
    ‖decoded (emit R hit τ a v) - mean w (values v)‖ ≤ rms w (values v) / 20 := by
  apply sparse_word_bound hw
  rw [sparseMean_cast]
  have he := coefficient_loss hd (τ : ℝ) haw
  exact (ratio_bound hw (values v) hg (fun i => (he i).1)
    (fun i => (he i).2.trans (sub_le_self _ (by exact_mod_cast ha i)))
    ((Finset.sum_le_sum fun i _ => (he i).2).trans hloss)).2

end KVReads.Li.Accuracy
