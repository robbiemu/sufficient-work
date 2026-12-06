module

public import KVReads.RefineKV.Feedback.Bounds
public import KVReads.RefineKV.Feedback.Rows
public import KVReads.RefineKV.Feedback.Passing
public import KVReads.RefineKV.Certificate
import Mathlib.Tactic

/-! Connect the box certificate and its analytic coefficients to the constructed rows. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

noncomputable def coefficients (h : Fin 6) : Coefficients :=
  ⟨boxMargin h 8, boxMargin h (9/2), boxDistortion h 8, boxDistortion h (9/2)⟩

theorem concrete_bounds (h : Fin 6) : CoefficientBounds (coefficients h) := by
  obtain ⟨hm, hLlo, hLhi, hU, hblo, hbhi⟩ := ratios h
  have hn := boxMargin_pos h
  exact ⟨hn, (lt_div_iff₀ hn).mp hm, (lt_div_iff₀ hn).mp hLlo,
    (div_lt_iff₀ hn).mp hLhi, (lt_div_iff₀ hn).mp hU,
    (div_pos_iff_of_pos_right hn).mp hblo, (div_lt_iff₀ hn).mp hbhi,
    distortion_lt h⟩

noncomputable def boxDeviation (p : PageId) (h : Fin 6) : ℝ :=
  logitBound h (boxHeight p (headCoordinate h))

private theorem logitBound_zero (h : Fin 6) : logitBound h 0 = 0 := by
  simp [logitBound]

private theorem queryScale_nonneg (h : Fin 6) : 0 ≤ queryScale h := by
  unfold queryScale
  positivity

private theorem logitBound_mono (h : Fin 6) : Monotone (logitBound h) := by
  intro a b hab
  change queryScale h * a / Real.sqrt 128 ≤ queryScale h * b / Real.sqrt 128
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hab (queryScale_nonneg h))
    (Real.sqrt_nonneg _)

/-- The exact one-coordinate projection attains the box bound at a corner. -/
theorem boxDeviation_isGreatest (p : PageId) (h : Fin 6) :
    IsGreatest {x : ℝ | ∃ k : Coordinate → ℝ,
      (∀ i, |k i| ≤ boxHeight p i) ∧ x = |queryLogit h k|} (boxDeviation p h) := by
  constructor
  · refine ⟨boxHeight p, fun i ↦ ?_, ?_⟩
    · rw [abs_of_nonneg (boxHeight_nonneg p i)]
    · rw [queryLogit_eq]
      exact (abs_of_nonneg (div_nonneg
        (mul_nonneg (queryScale_nonneg h) (boxHeight_nonneg p _)) (Real.sqrt_nonneg _))).symm
  · rintro x ⟨k, hk, rfl⟩
    rw [queryLogit_eq, abs_div, abs_mul, abs_of_nonneg (queryScale_nonneg h),
      abs_of_nonneg (Real.sqrt_nonneg _)]
    exact logitBound_mono h (hk _)

theorem abs_rowLogit_le_deviation (w : Fin 4) (p : PageId) (h : Fin 6) (i : Fin 32) :
    |rowLogit w p h i| ≤ boxDeviation p h :=
  (boxDeviation_isGreatest p h).2 ⟨key w p i, abs_key_le_box w p i, rfl⟩

/-- The original mixed representation builds this page out of its actual rows. -/
noncomputable def cachePage (w : Fin 4) (h : Fin 6) (p : PageId) : Page Value where
  rows := 32
  rows_pos := by decide
  score := rowLogit w p h
  value := rowValue
  delta := boxDeviation p h
  cap := 1
  deviation_le := by
    intro i
    rw [rowLogit_mean_zero, sub_zero]
    exact abs_rowLogit_le_deviation w p h i
  norm_value_le i := (norm_rowValue i).le

@[simp] theorem cachePage_centroidMass (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).centroidMass = 32 := by
  change (32 : ℝ) * Real.exp (realMean (rowLogit w p h)) = 32
  rw [rowLogit_mean_zero, Real.exp_zero, mul_one]

private theorem boxHeight_head (p : PageId) (h : Fin 6) :
    boxHeight p (headCoordinate h) = blockValue (blockOf h) 8 (9/2) p := by
  cases p with
  | inl i =>
      have hk : (headCoordinate h).val < 4 := (blockOf h).isLt
      simp [boxHeight, blockValue, hk]
  | inr q =>
      simp [boxHeight, blockValue, headCoordinate, Fin.ext_iff, eq_comm]

private theorem pairHeight_common (w : Fin 4) (i : Fin 256) (j : Fin 16) (h : Fin 6) :
    pairHeight w (.inl i) j (headCoordinate h) =
      if blockOf h = w ∧ j ≠ 0 then 0 else 8 := by
  have hk : (headCoordinate h).val < 4 := (blockOf h).isLt
  simp only [pairHeight, inl_mem_common, true_and, boxHeight, hk, ite_true]
  change (if (blockOf h).val = w.val ∧ j ≠ 0 then 0 else (8 : ℝ)) = _
  simp only [Fin.ext_iff]

private theorem pairHeight_target (w v : Fin 4) (i : Fin 64) (j : Fin 16) (h : Fin 6) :
    pairHeight w (.inr (v, i)) j (headCoordinate h) =
      if v = blockOf h then 9/2 else 0 := by
  simp only [pairHeight, inr_not_mem_common, false_and, ite_false, boxHeight]
  have heq : (headCoordinate h).val = v.val ↔ v = blockOf h := by
    change (blockOf h).val = v.val ↔ v = blockOf h
    rw [Fin.ext_iff, eq_comm]
  simp only [heq]

private theorem signed_pair_mass (x : ℝ) :
    (∑ r : Fin 2, Real.exp (pairSign r * x)) = 2 * Real.cosh x := by
  simp [Fin.sum_univ_two, Real.cosh_eq]
  ring

private theorem exactMass_from_pairs (w : Fin 4) (p : PageId) (h : Fin 6) :
    (cachePage w h p).exactMass = ∑ j : Fin 16,
      2 * Real.cosh (logitBound h (pairHeight w p j (headCoordinate h))) := by
  show (∑ i : Fin 32, Real.exp (rowLogit w p h i)) = _
  simp only [rowLogit_eq]
  change (∑ i : Fin 32, Real.exp (pairSign (rowIndex i).2 *
    logitBound h (pairHeight w p (rowIndex i).1 (headCoordinate h)))) = _
  rw [sum_rows (fun jr ↦ Real.exp (pairSign jr.2 *
    logitBound h (pairHeight w p jr.1 (headCoordinate h))))]
  exact Finset.sum_congr rfl fun j _ ↦ signed_pair_mass _

private theorem one_active_pair (x : ℝ) :
    (∑ j : Fin 16, 2 * Real.cosh (if j = 0 then x else 0)) = 30 + 2 * Real.cosh x := by
  calc
    _ = ∑ j : Fin 16, (2 + if j = 0 then 2 * Real.cosh x - 2 else 0) := by
      apply Finset.sum_congr rfl
      intro j _
      by_cases hj : j = 0 <;> simp [hj]
    _ = _ := by
      simp [Finset.sum_add_distrib, Finset.sum_ite_eq', nsmul_eq_mul]
      ring

theorem cachePage_exactMass (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).exactMass =
      32 + blockValue (blockOf h) (if blockOf h = w then boxMargin h 8 / 16 else boxMargin h 8)
        (boxMargin h (9/2)) p := by
  rw [exactMass_from_pairs]
  cases p with
  | inl i =>
      simp only [pairHeight_common, blockValue]
      by_cases hw : blockOf h = w
      · simp only [hw, true_and, ite_true]
        have hh (j : Fin 16) : logitBound h (if j ≠ 0 then 0 else 8) =
            if j = 0 then logitBound h 8 else 0 := by
          by_cases hj : j = 0 <;> simp [hj, logitBound_zero]
        simp_rw [hh]
        rw [one_active_pair, boxMargin]
        ring
      · simp [hw, nsmul_eq_mul, boxMargin]
        ring
  | inr q =>
      rcases q with ⟨v, i⟩
      simp only [pairHeight_target, blockValue]
      by_cases hv : v = blockOf h
      · simp [hv, nsmul_eq_mul, boxMargin]
        ring
      · norm_num [hv, logitBound_zero]

theorem cachePage_margin (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).massMargin = blockValue (blockOf h) (boxMargin h 8) (boxMargin h (9/2)) p := by
  rw [Page.massMargin, cachePage_centroidMass]
  change 32 * (Real.cosh (boxDeviation p h) - 1) = _
  rw [boxDeviation, boxHeight_head]
  cases p with
  | inl i => rfl
  | inr q =>
      by_cases hv : q.1 = blockOf h <;> simp [blockValue, hv, boxMargin, logitBound_zero]

theorem cachePage_distortion (w : Fin 4) (h : Fin 6) (p : PageId) :
    (cachePage w h p).distortion 1 =
      blockValue (blockOf h) (boxDistortion h 8) (boxDistortion h (9/2)) p := by
  rw [Page.distortion, cachePage_centroidMass]
  change 32 * (1 / 1 : ℝ) * Real.tanh (boxDeviation p h / 2) = _
  rw [div_self (by norm_num : (1 : ℝ) ≠ 0), mul_one, boxDeviation, boxHeight_head]
  cases p with
  | inl i => rfl
  | inr q =>
      by_cases hv : q.1 = blockOf h <;> simp [blockValue, hv, boxDistortion, logitBound_zero]

/-- The first row of the exact suffix has zero key and value, hence mass one. -/
theorem suffix_mass (h : Fin 6) : Real.exp (queryLogit h (fun _ ↦ 0)) = 1 := by
  simp [queryLogit_eq]

noncomputable def actualTable (w : Fin 4) (h : Fin 6) : PageTable PageId :=
  tableOfPages (cachePage w h) 1 1

theorem actualTable_eq (w : Fin 4) (h : Fin 6) :
    actualTable w h = table (coefficients h) w h := by
  unfold actualTable tableOfPages table
  congr 1
  · funext p
    exact cachePage_centroidMass _ _ _
  · funext p
    exact cachePage_exactMass _ _ _
  · funext p
    exact cachePage_margin _ _ _
  · funext p
    exact cachePage_distortion _ _ _

/-- Both policies use the original Eq. 4 certificate for every sharing head. -/
def passes (w : Fin 4) (S : Finset PageId) : Prop :=
  ∀ h, ((actualTable w h).totals S).bound ≤ 1/20

theorem concrete_passes_iff (w : Fin 4) (S : Finset PageId) :
    passes w S ↔ enough w S := by
  simp only [passes, actualTable_eq]
  exact passes_iff coefficients concrete_bounds w S

theorem concrete_initial_ranking (w : Fin 4) {p q : PageId}
    (hp : p ∈ common) (hq : q ∉ common) :
    sharedScore (actualTable w) ∅ q < sharedScore (actualTable w) ∅ p := by
  have he : actualTable w = fun h ↦ table (coefficients h) w h := funext (actualTable_eq w)
  rw [he]
  exact initial_ranking coefficients concrete_bounds w hp hq

theorem concrete_refreshed_ranking (w : Fin 4) {p q : PageId}
    (hp : p ∈ target w) (hq : q ∉ common) (ht : q ∉ target w) :
    sharedScore (actualTable w) common q < sharedScore (actualTable w) common p := by
  have he : actualTable w = fun h ↦ table (coefficients h) w h := funext (actualTable_eq w)
  rw [he]
  exact refreshed_ranking coefficients concrete_bounds w hp hq ht

/-- Acceptance under the checked certificate bounds the mixed output's distance
from dense attention at every head of the constructed cache. -/
theorem concrete_sound (w : Fin 4) (S : Finset PageId) (hS : passes w S) (h : Fin 6) :
    ‖denseOutput (cachePage w h) 1 (0 : Value) -
      mixedOutput (cachePage w h) S 1 (0 : Value)‖ ≤ 1/20 := by
  have hInitial : 0 < (1 : ℝ) + ∑ p, (cachePage w h p).centroidMass :=
    add_pos_of_pos_of_nonneg (by norm_num) (Finset.sum_nonneg fun p _ ↦ (cachePage w h p).centroidMass_pos.le)
  have hs := cachedBound_sound (cachePage w h) S 1 (0 : Value) 1
    (by norm_num) (by norm_num) (by simp) (fun _ ↦ le_rfl) hInitial
  rw [one_mul] at hs
  exact hs.trans (hS h)

end KVReads.RefineKV.Feedback
