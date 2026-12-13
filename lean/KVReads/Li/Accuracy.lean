module

public import KVReads.Li.Accuracy.Risk
public import KVReads.Li.Accuracy.Ratio
public import KVReads.Li.Accuracy.IntegerWork

/-!
# Section 8. Which words are emitted?

`oneHead` certifies the executable `emit` for any exact list of original hits.
The bad set is determined by the original tape, before any coupling to the
index. All heads can therefore use this theorem on the same probability space.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedWords
open KVReads.SharedMarks.ChargedAccuracy (tapeLaw)

variable {ι : Type*} [Fintype ι] [Nonempty ι] [DecidableEq ι]

/-- A fixed positive threshold, a fixed window and downward weight approximations
with the stated total loss suffice. The target is the mean under the original
weights, and the output consists of decoded finite FP32 words. -/
theorem oneHead {w : ι → ℝ} (hw : ∀ i, 0 < w i) (R : Finset ι) {τ : ℚ} (hτ : 0 < τ)
    (a : ι → ℚ) (ha : ∀ i, 0 ≤ a i) (haw : ∀ i, (a i : ℝ) ≤ w i)
    (hloss : ∑ i, (w i - (a i : ℝ)) ≤ (1 / 1024 : ℝ)^2 * ∑ i, w i)
    (v : ι → Fin 128 → FiniteBF16) :
    ∃ bad : Set (ι → ℝ), MeasurableSet bad ∧
      tapeLaw ι bad ≤ ENNReal.ofReal ((16 + 80^2) * (τ : ℝ) / ∑ i, w i) ∧
      ∀ u ∉ bad, (∀ i, u i ∈ Set.Ioc (0 : ℝ) 1) →
        ∀ hit : Finset ι, (∀ i, i ∈ hit ↔ i ∉ R ∧ u i ≤ w i / (τ : ℝ)) →
          ‖decoded (emit R hit τ a v) - mean w (values v)‖ ≤ rms w (values v) / 20 := by
  have ht : 0 < (τ : ℝ) := by exact_mod_cast hτ
  let l := light R (τ : ℝ) w
  refine ⟨failure w (values v) τ l, failure_measurable .., ?_, ?_⟩
  · have hl := light_bounds R hw ht
    exact failure_bound hw (values v) ht (fun i => (hl i).1)
      (fun i => (hl i).2.1) (fun i => (hl i).2.2)
  · intro u hgood hu hit hh
    have hd : ∀ i ∈ hit, i ∉ R := fun i hi => ((hh i).mp hi).1
    apply emit_of_good hw hd τ a ha haw hloss v
    rw [coefficients_eq_estimate ht hu hh]
    exact not_not.mp hgood

end KVReads.Li.Accuracy
