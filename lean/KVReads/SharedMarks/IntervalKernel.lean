module

public import KVReads.SharedMarks.IntervalLaw
public import Mathlib.Probability.Kernel.Composition.MeasureCompProd

/-!
# Revealing the exact real values of the new marks

For a fixed hit pattern, reorder the old residual tape as a pair consisting of
the newly paid values and the remaining hidden values. Its joint law is the
law of the paid vector composed with a constant kernel for the remaining
coordinates. This disintegration does not condition Lebesgue measure on an
individual point.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal ProbabilityTheory

namespace KVReads.SharedMarks

/-- After observing the full hit pattern and its lower-band values, the upper-band
completion kernel is independent of the values actually observed. Its output retains all
the remaining coordinates jointly. -/
theorem idealRevealDisintegration {ι : Type*} [Fintype ι] (s t : ι → ℝ) (hit : ι → Bool)
    (hs : ∀ i, s i < 1) (hst : ∀ i, s i ≤ t i) (ht : ∀ i, t i ≤ 1) :
    let lo i := if hit i then s i else t i
    let hi i := if hit i then t i else 1
    (ProbabilityTheory.cond (Measure.pi fun i => intervalLaw (s i) 1)
      (univ.pi fun i => Ioc (lo i) (hi i))).map
        (MeasurableEquiv.piEquivPiSubtypeProd (fun _ : ι => ℝ) (fun i => hit i = true)) =
      (Measure.pi fun i : {i // hit i = true} => intervalLaw (s i) (t i)) ⊗ₘ
        Kernel.const ({i // hit i = true} → ℝ)
          (Measure.pi fun i : {i // ¬ hit i = true} => intervalLaw (t i) 1) := by
  dsimp only
  let lo i := if hit i then s i else t i
  let hi i := if hit i then t i else 1
  have hslo (i : ι) : s i ≤ lo i := by
    dsimp only [lo]
    split <;> first | exact le_rfl | exact hst i
  have hhi (i : ι) : hi i ≤ 1 := by
    dsimp only [hi]
    split <;> first | exact le_rfl | exact ht i
  rw [(idealRectangleLaw s (fun _ => 1) lo hi hs hslo hhi).2, Measure.compProd_const,
    (measurePreserving_piEquivPiSubtypeProd (fun i => intervalLaw (lo i) (hi i))
      (fun i => hit i = true)).map_eq]
  congr 1
  · congr 1
    funext i
    simp [lo, hi, i.2]
  · congr 1
    funext i
    simp [lo, hi, i.2]

end KVReads.SharedMarks
