module

public import KVReads.Li.Accuracy.Energy
import Mathlib.Data.Nat.Size
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Directed weight loss

Only the coefficients on the same reported IDs change. Raising an already
sampled coefficient to the threshold can only reduce its downward error.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.SharedMarks.ChargedWords

variable {ι : Type*} {w : ι → ℝ}

/-- The two last-bit units allowed by the directed exponential suffice for the
aggregate loss budget at the paid reader's precision. -/
theorem loss_of_precision [Fintype ι] {a : ι → ℚ} (hD : 1 ≤ ∑ i, w i)
    (h : ∀ i, w i - (a i : ℝ) ≤ 2 / 2 ^ ((Fintype.card ι).size + 24)) :
    ∑ i, (w i - (a i : ℝ)) ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i := by
  let n := Fintype.card ι
  have hn : (n : ℝ) ≤ 2 ^ n.size := by exact_mod_cast (Nat.lt_size_self n).le
  calc
    _ ≤ ∑ _ : ι, (2 : ℝ) / 2 ^ (n.size + 24) := Finset.sum_le_sum fun i _ => h i
    _ = (n : ℝ) * (2 / 2 ^ (n.size + 24)) := by
      rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    _ ≤ 2 ^ n.size * (2 / 2 ^ (n.size + 24)) :=
      mul_le_mul_of_nonneg_right hn (by positivity)
    _ = (1 : ℝ) / 2 ^ 23 := by rw [pow_add]; field_simp
    _ ≤ _ := by linarith

theorem coefficient_loss [DecidableEq ι] {R hit : Finset ι}
    (hd : ∀ i ∈ hit, i ∉ R) (τ : ℝ) {a : ι → ℝ} (ha : ∀ i, a i ≤ w i) (i : ι) :
    0 ≤ coefficients R hit τ w i - coefficients R hit τ a i ∧
    coefficients R hit τ w i - coefficients R hit τ a i ≤ w i - a i := by
  by_cases hi : i ∈ hit
  · simp only [coefficients, hd i hi, hi, ↓reduceIte, zero_add]
    refine ⟨sub_nonneg.mpr (max_le_max (ha i) le_rfl), ?_⟩
    rcases le_total (w i) τ with h | h
    · rw [max_eq_right h, max_eq_right ((ha i).trans h)]
      linarith [ha i]
    · rw [max_eq_left h]
      exact sub_le_sub_left (le_max_left _ _) _
  · by_cases hr : i ∈ R <;> simp [coefficients, hr, hi, sub_nonneg.mpr (ha i)]

/-- Weighted Cauchy–Schwarz. Since `0 ≤ e i ≤ w i`, the factor `e i ^ 2 / w i`
is bounded by `e i`. The proof uses this inequality without division. -/
theorem numerator_loss [Fintype ι] [Nonempty ι] (hw : ∀ i, 0 < w i) (v : ι → Output)
    {e : ι → ℝ} (he : ∀ i, 0 ≤ e i) (hew : ∀ i, e i ≤ w i)
    (hloss : ∑ i, e i ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i) :
    ‖∑ i, e i • v i‖ ≤ (1 / 1024 : ℝ) * (∑ i, w i) * rms w v := by
  have hrow (i : ι) : (e i * ‖v i‖)^2 ≤ e i * (w i * ‖v i‖^2) := by
    rw [mul_pow, sq (e i), mul_assoc]
    exact mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right (hew i) (sq_nonneg _)) (he i)
  have hcs := Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) Finset.univ
    (r := fun i => e i * ‖v i‖) (f := e) (g := fun i => w i * ‖v i‖^2)
    (fun i _ => he i) (fun i _ => mul_nonneg (hw i).le (sq_nonneg _)) (fun i _ => hrow i)
  have hD := total_pos hw
  have hM := rms_nonneg w v
  have hnorm : ‖∑ i, e i • v i‖ ≤ ∑ i, e i * ‖v i‖ := by
    simpa only [norm_smul, Real.norm_of_nonneg (he _)] using
      norm_sum_le Finset.univ (fun i => e i • v i)
  refine hnorm.trans ?_
  apply (sq_le_sq₀ (Finset.sum_nonneg fun i _ => mul_nonneg (he i) (norm_nonneg _))
    (by positivity)).mp
  rw [energy_eq hw] at hcs
  refine hcs.trans ((mul_le_mul_of_nonneg_right hloss (by positivity)).trans_eq ?_)
  ring

end KVReads.Li.Accuracy
