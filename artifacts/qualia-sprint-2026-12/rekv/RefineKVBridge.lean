import KVReads.Moments.History
import KVReads.RefineKV.Certificate
import KVReads.RefineKV.ReadBudget.CountFloor

/-!
Compare the exact observation used by the score-feature proof with the
companion's exact-centroid RefineKV state. All scalars in these results are real.
-/

open scoped BigOperators
open KVReads.Moments KVReads.RefineKV

namespace Sprint.RefineKV

variable {V : Type*} [NormedAddCommGroup V]

/-- The page's certified score interval makes its actual rows a moment history. -/
noncomputable def asHistory (p : Page V) :
    History (realMean p.score - p.delta) (realMean p.score + p.delta) V where
  Row := Fin p.rows
  finiteRow := inferInstance
  nonemptyRow := ⟨⟨0, p.rows_pos⟩⟩
  score i := ⟨p.score i, by
    obtain ⟨hlo, hhi⟩ := abs_le.mp (p.deviation_le i)
    constructor <;> linarith⟩
  value := p.value

/-- A consumer of the *whole* score multiset can sum the row masses. -/
noncomputable def observedMass {r : ℕ} {a b : ℝ} (o : Observation r a b V) : ℝ :=
  (o.scores.map (fun s : Score a b ↦ Real.exp (s : ℝ))).sum

variable [NormedSpace ℝ V]

theorem observedMass_eq (p : Page V) (r : ℕ) :
    observedMass ((asHistory p).observe r) = p.exactMass :=
  (asHistory p).normalizer_from_scores

/-- A full-score observation supplies exactly the mass needed by the
companion's retained-state update when a fresh page opens. -/
theorem totals_insert_of_full_scores {P : Type*} [Fintype P] [DecidableEq P]
    (pages : P → Page V) (suffixMass vmax : ℝ) (opened : Finset P)
    {p : P} (hp : p ∉ opened) (r : ℕ) :
    (tableOfPages pages suffixMass vmax).totals (insert p opened) =
      ((tableOfPages pages suffixMass vmax).totals opened).update
        (pages p).centroidMass (observedMass ((asHistory (pages p)).observe r))
        (pages p).massMargin ((pages p).distortion vmax) := by
  rw [observedMass_eq]
  exact (tableOfPages pages suffixMass vmax).totals_insert opened hp

/-- This bound uses scalar score power sums. A header would have to supply
them or admissible enclosures for them at this query. -/
noncomputable def featureMass {r : ℕ} (p : Page V) (c : Coeff r) : ℝ :=
  ∑ j, c j * ∑ i, p.score i ^ (j : ℕ)

omit [NormedSpace ℝ V] in
theorem exactMass_le_featureMass {r : ℕ} (p : Page V) (c : Coeff r)
    (hu : ∀ i, Real.exp (p.score i) ≤ polyValue c (p.score i)) :
    p.exactMass ≤ featureMass p c := by
  calc
    p.exactMass ≤ ∑ i, polyValue c (p.score i) := Finset.sum_le_sum fun i _ ↦ hu i
    _ = featureMass p c := by
      simp only [featureMass, polyValue, Finset.mul_sum]
      rw [Finset.sum_comm]

omit [NormedSpace ℝ V] in
/-- The manuscript's three independent choices still give a lower bound
when each unknown gain is bounded by both its margin and a certified scalar
score-feature majorant. The opened set has a prescribed cardinality. -/
theorem feature_count_floor {P : Type*} [Fintype P] [DecidableEq P]
    {r k : ℕ} (pages : P → Page V) (suffixMass vmax : ℝ) (coeff : P → Coeff r)
    (hValid : (tableOfPages pages suffixMass vmax).Valid)
    (hu : ∀ p i, Real.exp ((pages p).score i) ≤ polyValue (coeff p) ((pages p).score i))
    (opened : Finset P) (hk : opened.card = k) :
    let a := tableOfPages pages suffixMass vmax
    let g := fun p ↦ min (a.margin p) (featureMass (pages p) (coeff p) - a.approxMass p)
    (a.relaxedTotals (topSum g k) (topSum a.margin k) (topSum a.distortion k)).bound
      ≤ (a.totals opened).bound := by
  intro a g
  have hGain (p : P) : a.gain p ≤ g p :=
    le_min (hValid.gain_le_margin p)
      (sub_le_sub_right (exactMass_le_featureMass (pages p) (coeff p) (hu p)) _)
  apply a.relaxedBound_le hValid opened
  · exact (Finset.sum_le_sum fun p _ ↦ hGain p).trans
      (sum_le_topPages (Finset.subset_univ opened) hk)
  · exact sum_le_topPages (Finset.subset_univ opened) hk
  · exact sum_le_topPages (Finset.subset_univ opened) hk
  · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      fun p _ _ ↦ hValid.margin_nonneg p
  · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      fun p _ _ ↦ hValid.distortion_nonneg p

#print axioms observedMass_eq
#print axioms totals_insert_of_full_scores
#print axioms exactMass_le_featureMass
#print axioms feature_count_floor

end Sprint.RefineKV
