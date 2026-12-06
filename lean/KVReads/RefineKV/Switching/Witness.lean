module

public import KVReads.RefineKV.Switching.Observation
public import KVReads.RefineKV.Switching.Certificate
public import KVReads.RefineKV.Switching.Ranking
public import KVReads.RefineKV.Certificate
import Mathlib.Tactic

/-! Derive the switching table and its output guarantee from the original rows. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Switching

open Feedback (Coordinate Value headCoordinate pairSign rowIndex sum_rows)

noncomputable def boxDeviation (p : PageId) (h : Fin 6) : ℝ :=
  logitBound (boxHeight p (headCoordinate h))

private theorem abs_queryLogit (h : Fin 6) (k : Coordinate → ℝ) :
    |queryLogit h k| = logitBound |k (headCoordinate h)| := by
  rw [queryLogit_eq, abs_div, abs_mul, abs_queryScale, abs_of_nonneg (Real.sqrt_nonneg _)]
  rfl

/-- The projection attains its maximum absolute deviation from the zero mean
at a corner of the observed box, also for the negative queries. -/
theorem boxDeviation_isGreatest (p : PageId) (h : Fin 6) :
    IsGreatest {x : ℝ | ∃ k : Coordinate → ℝ,
      (∀ i, |k i| ≤ boxHeight p i) ∧ x = |queryLogit h k|} (boxDeviation p h) := by
  constructor
  · refine ⟨boxHeight p, fun i => ?_, ?_⟩
    · rw [abs_of_nonneg (boxHeight_nonneg p i)]
    · rw [abs_queryLogit, abs_of_nonneg (boxHeight_nonneg p _)]
      rfl
  · rintro x ⟨k, hk, rfl⟩
    rw [abs_queryLogit, boxDeviation, logitBound, logitBound]
    gcongr
    exact hk _

noncomputable def cachePage (w : Fin 4) (h : Fin 6) (p : PageId) : Page Value where
  rows := 32
  rows_pos := by decide
  score := rowLogit w p h
  value := rowValue p
  delta := boxDeviation p h
  cap := valueCap p
  deviation_le := by
    intro i
    rw [rowLogit_mean_zero, sub_zero]
    exact (boxDeviation_isGreatest p h).2 ⟨key w p i, abs_key_le_box w p i, rfl⟩
  norm_value_le i := (norm_rowValue p i).le

@[simp] theorem cachePage_centroidMass (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).centroidMass = 32 := by
  change (32 : ℝ) * Real.exp (realMean (rowLogit w p h)) = 32
  rw [rowLogit_mean_zero, Real.exp_zero, mul_one]

private theorem boxHeight_head (p : PageId) (h : Fin 6) :
    boxHeight p (headCoordinate h) = blockValue (blockOf h) 12 8 1 p := by
  have hk : (headCoordinate h).val < 4 := (blockOf h).isLt
  rcases p with i | ⟨j, i⟩ | i
  · simp [boxHeight, blockValue, hk]
  · simp [boxHeight, blockValue, headCoordinate, blockOf, Fin.ext_iff, eq_comm]
  · simp [boxHeight, blockValue, hk]

private theorem pairHeight_head (w : Fin 4) (p : PageId) (j : Fin 16) (h : Fin 6) :
    pairHeight w p j (headCoordinate h) =
      if p ∈ common ∧ blockOf h = w ∧ j ≠ 0 then 0 else blockValue (blockOf h) 12 8 1 p := by
  have heq : (headCoordinate h).val = w.val ↔ blockOf h = w := by
    change (blockOf h).val = w.val ↔ blockOf h = w
    exact Fin.ext_iff.symm
  simp only [pairHeight, heq, boxHeight_head]

/-- Switching the sign of the query swaps the two weights in a pair. -/
private theorem signed_pair_mass (h : Fin 6) (x : ℝ) :
    (∑ r : Fin 2, Real.exp (pairSign r * (queryScale h * x / Real.sqrt 128))) =
      2 * Real.cosh (logitBound x) := by
  rw [Fin.sum_univ_two, Feedback.pairSign_zero, Feedback.pairSign_one, one_mul, neg_one_mul]
  unfold queryScale logitBound
  split <;> simp only [neg_mul, neg_div, neg_neg, Real.cosh_eq] <;> ring

private theorem exactMass_from_pairs (w : Fin 4) (p : PageId) (h : Fin 6) :
    (cachePage w h p).exactMass = ∑ j : Fin 16,
      2 * Real.cosh (logitBound (pairHeight w p j (headCoordinate h))) := by
  show (∑ i : Fin 32, Real.exp (rowLogit w p h i)) = _
  simp only [rowLogit_eq]
  rw [sum_rows (fun jr => Real.exp (pairSign jr.2 *
    (queryScale h * pairHeight w p jr.1 (headCoordinate h) / Real.sqrt 128)))]
  exact Finset.sum_congr rfl fun j _ => signed_pair_mass h _

private theorem logitBound_zero : logitBound 0 = 0 := by simp [logitBound]

private theorem one_active_pair (x : ℝ) :
    (∑ j : Fin 16, 2 * Real.cosh (logitBound (if j ≠ 0 then 0 else x))) =
      32 + boxMargin x / 16 := by
  calc
    _ = ∑ j : Fin 16, (2 + if j = 0 then 2 * Real.cosh (logitBound x) - 2 else 0) := by
      apply Finset.sum_congr rfl
      intro j _
      by_cases hj : j = 0 <;> simp [hj, logitBound_zero]
    _ = _ := by
      simp [Finset.sum_add_distrib, Finset.sum_ite_eq', nsmul_eq_mul, boxMargin]
      ring

theorem cachePage_exactMass (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).exactMass =
      32 + blockValue (blockOf h) (if blockOf h = w then m / 16 else m) n c p := by
  rw [exactMass_from_pairs]
  simp only [pairHeight_head]
  rcases p with i | ⟨j, i⟩ | i
  · by_cases hw : blockOf h = w
    · simp only [inl_mem_common, hw, true_and, ite_true, blockValue]
      exact one_active_pair 12
    · simp [hw, blockValue, nsmul_eq_mul, m, boxMargin]
      ring
  · by_cases hj : j = blockOf h
    · simp [hj, blockValue, nsmul_eq_mul, n, boxMargin]
      ring
    · norm_num [hj, blockValue, logitBound_zero]
  · simp [blockValue, nsmul_eq_mul, c, boxMargin]
    ring

theorem cachePage_margin (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).massMargin = blockValue (blockOf h) m n c p := by
  rw [Page.massMargin, cachePage_centroidMass]
  change 32 * (Real.cosh (boxDeviation p h) - 1) = _
  rw [boxDeviation, boxHeight_head]
  rcases p with i | ⟨j, i⟩ | i
  · rfl
  · by_cases hj : j = blockOf h <;> simp [blockValue, hj, n, boxMargin, logitBound_zero]
  · rfl

theorem cachePage_distortion (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).distortion 1 = blockValue (blockOf h) a b f p := by
  rw [Page.distortion, cachePage_centroidMass, div_one]
  change 32 * valueCap p * Real.tanh (boxDeviation p h / 2) = _
  rw [boxDeviation, boxHeight_head]
  rcases p with i | ⟨j, i⟩ | i
  · rfl
  · by_cases hj : j = blockOf h <;>
      simp [blockValue, hj, valueCap, b, boxDistortion, logitBound_zero]
  · rfl

theorem suffix_mass (w : Fin 4) (h : Fin 6) :
    Real.exp (queryLogit h (observations w).suffixKey) = 1 := by
  simp [queryLogit_eq, observations]

noncomputable def actualTable (w : Fin 4) (h : Fin 6) : PageTable PageId :=
  tableOfPages (cachePage w h) 1 1

/-- Every coefficient used for ranking and stopping agrees with the row model. -/
theorem actualTable_eq (w : Fin 4) (h : Fin 6) : actualTable w h = table w h := by
  unfold actualTable tableOfPages table
  congr 1
  · funext p
    exact cachePage_centroidMass w h p
  · funext p
    exact cachePage_exactMass w h p
  · funext p
    exact cachePage_margin w h p
  · funext p
    exact cachePage_distortion w h p

/-- The ranked score uses the current mixed mass of the original rows. -/
theorem headScore_from_rows (w : Fin 4) (h : Fin 6) (S : Finset PageId) (p : PageId) :
    headScore w h S p =
      let pages := cachePage w h
      let Z := mixedMass pages S 1
      (pages p).massMargin / (Z + remainingMargin pages S) + (pages p).distortion 1 / Z := by
  rw [headScore, ← actualTable_eq, actualTable, totals_tableOfPages]
  rfl

theorem concrete_passes_iff (w : Fin 4) (S : Finset PageId) :
    (∀ h, ((actualTable w h).totals S).bound ≤ 1 / 20) ↔ enough w S := by
  simp only [actualTable_eq]
  exact passes_iff w S

/-- The Euclidean error on every sharing head is at most 5% of the global
value cap. The numerical replay separately checks BF16 rounding. -/
theorem concrete_sound (w : Fin 4) (S : Finset PageId) (hS : passes w S) (h : Fin 6) :
    ‖denseOutput (cachePage w h) 1 (0 : Value) -
      mixedOutput (cachePage w h) S 1 (0 : Value)‖ ≤ 1 / 20 := by
  have hInitial : 0 < (1 : ℝ) + ∑ p, (cachePage w h p).centroidMass :=
    add_pos_of_pos_of_nonneg (by norm_num) (Finset.sum_nonneg fun p _ =>
      (cachePage w h p).centroidMass_pos.le)
  have hs := cachedBound_sound (cachePage w h) S 1 (0 : Value) 1
    (by norm_num) (by norm_num) (by simp) (fun p => (valueCap_bounds p).2) hInitial
  rw [one_mul, ← actualTable, actualTable_eq] at hs
  exact hs.trans (hS h)

end KVReads.RefineKV.Switching
