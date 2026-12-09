module

public import KVReads.SharedMarks.ChargedAccuracyRisk
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Risk over the head-level pairs of a precommitted grid

Each test uses the same `u : ι → ℝ`. Only the head weights and planned cutoff change.
The terminal bound uses the paid weight envelope and the length-scaled target.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

variable {ι H J E : Type*} [Fintype ι] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Bounds for the original reference and every pool weight of a head. -/
structure Envelope (w : ι → ℝ) (a B R : ℝ) : Prop where
  lower_pos : 0 < a
  lower_ref : a ≤ 1
  upper_ref : 1 ≤ B
  lower_row : ∀ i, a ≤ w i
  upper_row : ∀ i, w i ≤ B
  ratio : B / a ≤ R

/-- A test at a single fixed pair is a function of finitely many threshold comparisons. -/
theorem measurableSet_htWeights (τ : ℝ) (w : ι → ℝ) (P : (ι → ℝ) → Prop) :
    MeasurableSet {u | P (htWeights τ w u)} := by
  classical
  let mask (u : ι → ℝ) (i : ι) : Bool := if u i ≤ w i / τ then true else false
  have hm : Measurable mask := measurable_pi_iff.2 fun i =>
    Measurable.ite ((measurable_pi_apply i) measurableSet_Iic) measurable_const measurable_const
  let test := {b : ι → Bool | P (fun i => if b i then τ else 0)}
  have htest := hm test.to_countable.measurableSet
  convert htest using 1
  ext u
  change P (htWeights τ w u) ↔ P (fun i => if mask u i then τ else 0)
  have heq : htWeights τ w u = (fun i => if mask u i then τ else 0) := by
    funext i
    by_cases hi : u i ≤ w i / τ <;> simp [htWeights, coeff, mask, hi]
  rw [heq]

/-- The terminal precommitment follows from the manuscript's ceiling and its lower target. -/
theorem terminal_target_of_ceil {α β R n t : ℝ} (hβ : 0 < β)
    (htarget : (⌈8 * (1 + (α ^ 2)⁻¹) * R / β⌉₊ : ℝ) ≤ n * t) :
    8 * (1 + (α ^ 2)⁻¹) * R ≤ n * t * β :=
  (div_le_iff₀ hβ).mp ((Nat.le_ceil _).trans htarget)

/-- A normalized cutoff gives a valid HT height, even when the last cutoff equals one. -/
theorem threshold_valid {t B : ℝ} (ht : 0 < t) (ht₁ : t ≤ 1) (hB : 0 < B) :
    0 < B / t ∧ B ≤ B / t :=
  ⟨div_pos hB ht, (le_div_iff₀ ht).2 (mul_le_of_le_one_right hB.le ht₁)⟩

/-- The intermediate ratio bound and the final half-budget for a terminal level. -/
theorem terminalGridRisk {α β a B R t : ℝ} (w : ι → ℝ) (ref : E) (v : ι → E)
    (bounds : Envelope w a B R) (hα : 0 < α) (ht : 0 < t) (ht₁ : t ≤ 1)
    (htarget : 8 * (1 + (α ^ 2)⁻¹) * R ≤ rowCount ι * t * β) :
    (tapeLaw ι).real {u | bad α (B / t) w ref v u} ≤
      4 * R / (rowCount ι * t) * (1 + (α ^ 2)⁻¹) ∧
    4 * R / (rowCount ι * t) * (1 + (α ^ 2)⁻¹) ≤ β / 2 := by
  have hB := zero_lt_one.trans_le bounds.upper_ref
  have hR := (div_pos hB bounds.lower_pos).trans_le bounds.ratio
  have hw (i : ι) := bounds.lower_pos.trans_le (bounds.lower_row i)
  obtain ⟨hτ, hBτ⟩ := threshold_valid ht ht₁ hB
  have hn : 0 < rowCount ι := rowCount_pos
  have hnt := mul_pos hn ht
  have hD := mass_pos (fun i => (hw i).le)
  have hratio : B / t / mass w ≤ R / (rowCount ι * t) := by
    apply (div_le_div_iff₀ hD hnt).2
    calc
      B / t * (rowCount ι * t) = B * rowCount ι := by field_simp
      _ ≤ (R * a) * rowCount ι := mul_le_mul_of_nonneg_right
        ((div_le_iff₀ bounds.lower_pos).mp bounds.ratio) hn.le
      _ = R * (a * rowCount ι) := by ring
      _ ≤ R * mass w := mul_le_mul_of_nonneg_left
        (mass_lower bounds.lower_ref bounds.lower_row) hR.le
  constructor
  · refine (terminalRisk w ref v hα hτ hw (fun i => (bounds.upper_row i).trans hBτ)).trans ?_
    calc
      _ = (4 * (1 + (α ^ 2)⁻¹)) * (B / t / mass w) := by ring
      _ ≤ (4 * (1 + (α ^ 2)⁻¹)) * (R / (rowCount ι * t)) :=
        mul_le_mul_of_nonneg_left hratio (by positivity)
      _ = _ := by ring
  · rw [div_mul_eq_mul_div]
    apply (div_le_iff₀ hnt).2
    linarith only [htarget]

/-- The scheduled terminal level always accepts. Earlier levels use the earned comparison. -/
def levelFailure (last j : J) (α β τ B : ℝ) (w : ι → ℝ) (ref : E) (v : ι → E)
    (u : ι → ℝ) : Prop :=
  (j = last ∨ earned α β τ B w u) ∧ bad α τ w ref v u

/-- A single original mark function indexes the entire union. -/
def plannedFailure (last : J) (α β : ℝ) (B : H → ℝ) (t : J → ℝ) (w : H → ι → ℝ)
    (ref : E) (v : ι → E) : Set (ι → ℝ) :=
  {u | ∃ h j, levelFailure last j α β (B h / t j) (B h) (w h) ref v u}

theorem plannedFailure_measurableSet [Fintype H] [Fintype J] (last : J) (α β : ℝ)
    (B : H → ℝ) (t : J → ℝ) (w : H → ι → ℝ) (ref : E) (v : ι → E) :
    MeasurableSet (plannedFailure last α β B t w ref v) := by
  simp only [plannedFailure, ofPred_exists]
  apply MeasurableSet.iUnion
  intro h
  apply MeasurableSet.iUnion
  intro j
  exact measurableSet_htWeights _ _ (fun x =>
    (j = last ∨ (B h / t j) * B h * rowCount ι ≤ α ^ 2 * β * mass x ^ 2) ∧
      α * rms (w h) ref v < ‖mean x ref v - mean (w h) ref v‖)

/-- One unconditional union bound over all fixed head-level pairs. No independence between
heads, between levels, or between acceptance and error is assumed. -/
theorem plannedRisk [Fintype H] [Fintype J] (last : J) {α β R : ℝ}
    (a B : H → ℝ) (t : J → ℝ) (w : H → ι → ℝ) (ref : E) (v : ι → E)
    (bounds : ∀ h, Envelope (w h) (a h) (B h) R)
    (hα : 0 < α) (hβ : 0 < β) (ht : ∀ j, 0 < t j) (ht₁ : ∀ j, t j ≤ 1)
    (htarget : 8 * (1 + (α ^ 2)⁻¹) * R ≤ rowCount ι * t last * β) :
    (tapeLaw ι).real (plannedFailure last α β B t w ref v) ≤
      (Fintype.card H : ℝ) * Fintype.card J * β := by
  let P (h : H) (j : J) := {u | levelFailure last j α β (B h / t j) (B h) (w h) ref v u}
  have hpair (h : H) (j : J) : (tapeLaw ι).real (P h j) ≤ β := by
    by_cases hj : j = last
    · subst j
      have hR := terminalGridRisk (w h) ref v (bounds h) hα (ht last) (ht₁ last) htarget
      refine (measureReal_mono (s₁ := P h last) (s₂ := {u | bad α (B h / t last) (w h) ref v u})
        (fun _ hu => hu.2)).trans ?_
      exact (hR.1.trans hR.2).trans (by linarith)
    · obtain ⟨hτ, hBτ⟩ := threshold_valid (ht j) (ht₁ j) (zero_lt_one.trans_le (bounds h).upper_ref)
      have he := earnedRisk (w h) ref v hα hβ hτ (bounds h).upper_ref
        (fun i => (bounds h).lower_pos.trans_le ((bounds h).lower_row i)) (bounds h).upper_row hBτ
      have hsub : P h j ⊆ {u | earned α β (B h / t j) (B h) (w h) u ∧
          bad α (B h / t j) (w h) ref v u} := fun _ hu => ⟨hu.1.resolve_left hj, hu.2⟩
      exact (measureReal_mono hsub).trans he
  have hunion : plannedFailure last α β B t w ref v = ⋃ h, ⋃ j, P h j := by
    ext u
    simp [plannedFailure, P]
  rw [hunion]
  calc
    _ ≤ ∑ h, (tapeLaw ι).real (⋃ j, P h j) := measureReal_iUnion_fintype_le _
    _ ≤ ∑ h, ∑ j, (tapeLaw ι).real (P h j) :=
      Finset.sum_le_sum fun h _ => measureReal_iUnion_fintype_le _
    _ ≤ ∑ _ : H, ∑ _ : J, β :=
      Finset.sum_le_sum fun h _ => Finset.sum_le_sum fun j _ => hpair h j
    _ = _ := by simp [mul_assoc]

/-- With the manuscript's budget allocation and ceiling, simultaneous risk is at most δ₀. -/
theorem scheduledRisk [Fintype H] [Nonempty H] [Fintype J] (last : J) {α δ₀ R : ℝ}
    (a B : H → ℝ) (t : J → ℝ) (w : H → ι → ℝ) (ref : E) (v : ι → E)
    (bounds : ∀ h, Envelope (w h) (a h) (B h) R)
    (hα : 0 < α) (hδ : 0 < δ₀) (ht : ∀ j, 0 < t j) (ht₁ : ∀ j, t j ≤ 1)
    (htarget : let β := δ₀ / ((Fintype.card H : ℝ) * Fintype.card J)
               (⌈8 * (1 + (α ^ 2)⁻¹) * R / β⌉₊ : ℝ) ≤ rowCount ι * t last) :
    (tapeLaw ι).real
      (plannedFailure last α (δ₀ / ((Fintype.card H : ℝ) * Fintype.card J)) B t w ref v) ≤ δ₀ := by
  let : Nonempty J := ⟨last⟩
  have hH : 0 < (Fintype.card H : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hJ : 0 < (Fintype.card J : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hβ := div_pos hδ (mul_pos hH hJ)
  refine (plannedRisk last a B t w ref v bounds hα hβ ht ht₁ (terminal_target_of_ceil hβ htarget)).trans_eq ?_
  field_simp

end
end KVReads.SharedMarks.ChargedAccuracy
