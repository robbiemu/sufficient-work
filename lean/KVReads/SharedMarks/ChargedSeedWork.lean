module

public import KVReads.SharedMarks.ChargedSeedCall
public import KVReads.SharedMarks.ChargedCapWork

/-!
# Work of the shared local mark streams on independent inputs

The potential calculation for a row and band is paid only if the ordered
gap process selects that row in that band. We sum over the full horizon
so stopping adaptively can only lower the actual work.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedScores ChargedBF16Call ChargedReader ChargedGapLaw
open ChargedLevelArithmetic ChargedWorkMeasure

noncomputable section

variable {H κ : Type*} [Fintype H] {n d : ℕ}

def entered (p : Parameters H) (k : ℕ) (j : Fin (k + 1)) (i : Fin n) :
    Set (GapSeeds n (cutoffs p n k)) :=
  {g | entryBand 0 (cutoffs p n k) (RelEmbedding.refl (α := Fin n) (· ≤ ·)) g i =
    some (cutoffIndex p n k j)}

def entryMass (p : Parameters H) (n k : ℕ) : ℝ≥0∞ :=
  ∑ j : Fin (k + 1), ∑ i : Fin n, gapSeedsLaw n (cutoffs p n k) (entered p k j i)

def markFee (input : Data H κ n d) (p : Parameters H) (k : ℕ) (a : ℝ) (degree : ℕ)
    (j : Fin (k+1)) (i : Fin n) : ℝ → ℝ≥0∞ :=
  stageBudget (markAmbiguity (fun h => input.numerator h i) p.upper d (fixedCap d)
    (n+1) (target p k) k j) a degree

def markBudget (input : Data H κ n d) (p : Parameters H) (k : ℕ) (a : ℝ) (degree : ℕ)
    (z : Seeds p n k) : ℝ≥0∞ :=
  ∑ j : Fin (k+1), ∑ i : Fin n,
    (entered p k j i).indicator (fun _ => 1) z.1 *
      markFee input p k a degree j i (z.2 (cutoffIndex p n k j).castSucc i)

theorem expected_markBudget_paid (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) {a : ℝ} (ha : 1 ≤ a) (degree : ℕ)
    (henter : ∀ j (i : Fin n), MeasurableSet (entered p k j i)) :
    ∫⁻ z, markBudget input p k a degree z ∂seedMeasure p n k ≤
      entryMass p n k * (ENNReal.ofReal (a^degree) +
        ENNReal.ofReal (a^degree * (4 * Fintype.card H * (k+1)) * ChargedBits.geometricMoment degree)) := by
  let fee := ENNReal.ofReal (a^degree) +
    ENNReal.ofReal (a^degree * (4 * Fintype.card H * (k+1)) * ChargedBits.geometricMoment degree)
  let f (j : Fin (k+1)) (i : Fin n) (z : Seeds p n k) :=
    (entered p k j i).indicator (fun _ => (1 : ℝ≥0∞)) z.1 *
      markFee input p k a degree j i (z.2 (cutoffIndex p n k j).castSucc i)
  have hm j i : Measurable (markFee input p k a degree j i) :=
    stageBudget_measurable _ (markAmbiguity_measurable _ _ _ _ _ _ _ _) _ _
  have hm' j i : Measurable (f j i) :=
    ((measurable_const.indicator (henter j i)).comp measurable_fst).mul
      ((hm j i).comp ((evalLocal_preserving p n k (cutoffIndex p n k j).castSucc i).measurable.comp
        measurable_snd))
  let g (j : Fin (k+1)) (i : Fin n) :=
    gapSeedsLaw n (cutoffs p n k) (entered p k j i) * fee
  have hf j i : ∫⁻ z, f j i z ∂seedMeasure p n k ≤ g j i := by
    have he := evalLocal_preserving p n k (cutoffIndex p n k j).castSucc i
    let w (z : LocalSeeds n (cutoffs p n k)) :=
      markFee input p k a degree j i (z (cutoffIndex p n k j).castSucc i)
    have hmp : Measurable w := (hm j i).comp he.measurable
    rw [show (∫⁻ z, f j i z ∂seedMeasure p n k) =
      gapSeedsLaw n (cutoffs p n k) (entered p k j i) *
      (∫⁻ l, w l ∂localSeedsLaw n (cutoffs p n k)) from
      independent_pay _ _ (henter j i) w hmp]
    apply mul_le_mul_right
    unfold w
    rw [← lintegral_map (hm j i) he.measurable, he.map_eq]
    exact expected_markBudget _ _ d (fixedCap d) (n+1) (target p k) k j hd
      (fun h => fixedCap_spec hd _ _ _) hB ha degree
  unfold markBudget
  change (∫⁻ z, ∑ j, ∑ i, f j i z ∂seedMeasure p n k) ≤ _
  refine (sum_charges _ (fun j z => ∑ i, f j i z)
    (fun j => Finset.measurable_sum _ (fun i _ => hm' j i)) (fun j => ∑ i, g j i)
    (fun j => sum_charges _ (f j) (hm' j) (g j) (hf j))).trans_eq ?_
  simp only [g, entryMass, Finset.sum_mul, fee]

end
end KVReads.SharedMarks.ChargedSeedCall
