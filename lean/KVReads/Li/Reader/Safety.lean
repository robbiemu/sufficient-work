module

public import KVReads.Li.Reader.Emit

/-! # The call-wide FP32 guarantee

All tests use the same tape. Take a union bound over tests, and only
then pull the exceptional set back to the reader's random bits. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open Finset
open Halfspace (precision lookup)
open SharedMarks.ChargedAccuracy (tapeLaw)

/-- The exact simultaneous risk bound, strictly smaller than one twentieth. -/
def risk : ℚ := 401 / 8192

theorem risk_lt : (risk:ℝ) < 1/20 := by norm_num [risk]

variable {B m H : ℕ} [NeZero B] [NeZero m]
variable {s : Scores B m H} {v : Summary B H}

private theorem head_risk (hv : Sound s v) (h : Fin H) :
    (16 + 80^2) * ((paidLevel v h).threshold (precision (B*m)):ℝ) / mass s h ≤
      (risk:ℝ) / H := by
  have hD : 0 < mass s h := zero_lt_one.trans_le (mass_ge_one s h)
  have hn := Fin.pos h
  refine (div_le_div_of_nonneg_right
    (mul_le_mul_of_nonneg_left (hv.paid_range h).2 (by positivity)) hD.le).trans_eq ?_
  norm_num [sampleBudget, risk]
  field_simp
  ring

private theorem test_union {ι : Type} [Fintype ι] [NeZero H]
    (bad : Fin H → Set (ι → ℝ))
    (hbad : ∀ h, tapeLaw ι (bad h) ≤ ENNReal.ofReal ((risk:ℝ) / H)) :
    tapeLaw ι (⋃ h, bad h) ≤ ENNReal.ofReal risk := by
  apply (measure_iUnion_fintype_le _ _).trans
  apply (sum_le_sum (s := univ) (fun h _ => hbad h)).trans
  have hr : 0 ≤ (risk:ℝ) / H := by unfold risk; positivity
  rw [← ENNReal.ofReal_sum_of_nonneg (fun _ _ => hr), sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul, mul_div_cancel₀ _ (by exact_mod_cast NeZero.ne H)]

theorem tape_safety [NeZero H] (hv : Sound s v) (R : Window B m) (V : Values B m) (w : ℕ) :
    ∃ bad : Set (Address B m → ℝ), MeasurableSet bad ∧
      tapeLaw (Address B m) bad ≤ ENNReal.ofReal risk ∧
      ∀ u ∉ bad, (∀ a, u a ∈ Set.Ioc (0:ℝ) 1) → ∀ r : Reports B m H,
        ExactLists s R (paidLevel v) u (hits R r) →
        Accurate s V (issue s v (paidLevel v) R V w r) := by
  have hs (h : Fin H) := Accuracy.oneHead (weight_pos s h) (addresses R)
    (Level.positive (hv.paid_valid h) (precision (B*m))) (approximant s v h)
    (fun _ => Weight.nonneg _ _) (fun a => (hv.approx h a).1) (hv.loss h) V
  choose bad hm hb ho using hs
  refine ⟨⋃ h, bad h, MeasurableSet.iUnion hm, test_union bad ?_, ?_⟩
  · exact fun h => (hb h).trans (ENNReal.ofReal_le_ofReal (head_risk hv h))
  · intro u hu hp r hr h
    rw [issued_words _ _ (g := paidLevel v) hv.paid_valid]
    exact ho h u (fun he => hu (Set.mem_iUnion.mpr ⟨h, he⟩)) hp _ (hr h)

/-- This statement talks about the actual random input of the gap algorithm.
Within a block even the sure hits use the same row mark as every other test. -/
theorem stream_safety [NeZero H] (hv : Sound s v) (R : Window B m) (V : Values B m) (w : ℕ) :
    ∃ bad : Set (Seeds B m), MeasurableSet bad ∧ law B m bad ≤ ENNReal.ofReal risk ∧
      ∀ᵐ z ∂law B m, z ∉ bad → ∀ r : Reports B m H,
        Matched s v (paidLevel v) z r → Accurate s V (issue s v (paidLevel v) R V w r) := by
  obtain ⟨bad,hm,hb,ho⟩ := tape_safety hv R V w
  have hc : ∀ j, 0 < caps v (paidLevel v) m j :=
    Grid.cap_pos hv.paid_valid hv.positive _
  have hu : ∀ j, caps v (paidLevel v) m j ≤ 1 := fun j => Grid.cap_unit _ _ _ j
  have h := complete_preserving m hc hu
  refine ⟨complete (caps v (paidLevel v) m) ⁻¹' bad, hm.preimage h.measurable,
    (h.measure_preimage hm.nullMeasurableSet).trans_le hb, ?_⟩
  filter_upwards [complete_support m hc hu] with z hz
  exact fun hgood r hmatched => ho _ hgood hz r (hmatched.exact R)

end KVReads.Li
