module

public import KVReads.SharedMarks.ChargedAccuracyRows
public import KVReads.SharedMarks.ChargedDiscovery
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Generating the complete marked tape from independent band randomness

Each row has a fresh coin uniform and a separate local uniform at every
preplanned band, followed by a residual uniform. The row retains its first
installed mark. Independent copies across rows give the joint tape law.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedBandLaw

noncomputable section

abbrev unitLaw := intervalLaw 0 1

/-- Coin uniform, local uniform, then the independent remainder of this row's source. -/
def Seed : List ℝ → Type
  | [] => ℝ
  | _ :: ts => ℝ × ℝ × Seed ts

instance seedMeasurableSpace : (ts : List ℝ) → MeasurableSpace (Seed ts)
  | [] => inferInstanceAs (MeasurableSpace ℝ)
  | _ :: ts => (borel ℝ).prod ((borel ℝ).prod (seedMeasurableSpace ts))

def seedLaw : (ts : List ℝ) → Measure (Seed ts)
  | [] => unitLaw
  | _ :: ts => unitLaw.prod (unitLaw.prod (seedLaw ts))

instance seedProbability (ts : List ℝ) : IsProbabilityMeasure (seedLaw ts) := by
  induction ts with
  | nil => exact ChargedAccuracy.unitIntervalProbability
  | cons t ts ih =>
    change IsProbabilityMeasure (unitLaw.prod (unitLaw.prod (seedLaw ts)))
    infer_instance

/-- Conditionally reveal the next band with this hazard on a previously unseen row. -/
def hazard (s t : ℝ) : ℝ := (t - s) / (1 - s)

def affineMark (s t w : ℝ) : ℝ := s + (t - s) * w

def choose {X : Type*} (s t : ℝ) (next : X → ℝ) (z : ℝ × ℝ × X) : ℝ :=
  if z.1 ≤ hazard s t then affineMark s t z.2.1 else next z.2.2

/-- Process the bands in order, installing one mark on first entry. -/
def rowMark (s : ℝ) : (ts : List ℝ) → Seed ts → ℝ
  | [], z => affineMark s 1 z
  | t :: ts, z => choose s t (rowMark t ts) z

/-- Endpoints are nondecreasing and bounded by one; empty bands are allowed. -/
def Valid (s : ℝ) : List ℝ → Prop
  | [] => True
  | t :: ts => s ≤ t ∧ t ≤ 1 ∧ Valid t ts

private theorem hazard_range {s t : ℝ} (hs : s < 1) (hst : s ≤ t) (ht : t ≤ 1) :
    0 ≤ hazard s t ∧ hazard s t ≤ 1 :=
  ⟨div_nonneg (sub_nonneg.mpr hst) (sub_pos.mpr hs).le,
    (div_le_one (sub_pos.mpr hs)).mpr (sub_le_sub_right ht s)⟩

private theorem hazard_compl {s : ℝ} (hs : s < 1) (t : ℝ) :
    1 - hazard s t = (1 - t) / (1 - s) := by
  unfold hazard
  field_simp [(sub_pos.mpr hs).ne']
  ring

private theorem measurable_choose {X : Type*} [MeasurableSpace X] (s t : ℝ)
    {next : X → ℝ} (hn : Measurable next) : Measurable (choose s t next) := by
  apply Measurable.ite (measurable_fst measurableSet_Iic)
  · unfold affineMark
    fun_prop
  · exact hn.comp (measurable_snd.comp measurable_snd)

theorem measurable_rowMark (s : ℝ) (ts : List ℝ) : Measurable (rowMark s ts) := by
  induction ts generalizing s with
  | nil =>
    change Measurable (fun w : ℝ => affineMark s 1 w)
    unfold affineMark
    fun_prop
  | cons t ts ih => exact measurable_choose s t (ih t)

/-- Push forward one independent coin, local word, and tail. No history is conditioned
on in this identity: both the selected band's value and the unused tail are explicit. -/
private theorem choose_law {X : Type*} [MeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    (s t : ℝ) {next : X → ℝ} (hn : Measurable next)
    (hp : 0 ≤ hazard s t) (hp₁ : hazard s t ≤ 1) :
    (unitLaw.prod (unitLaw.prod μ)).map (choose s t next) =
      ENNReal.ofReal (hazard s t) • unitLaw.map (affineMark s t) +
      ENNReal.ofReal (1 - hazard s t) • μ.map next := by
  let A := Iic (hazard s t)
  have hA : MeasurableSet A := measurableSet_Iic
  have hhit := ChargedAccuracy.unitHit_probability hp hp₁
  have hP : unitLaw A = ENNReal.ofReal (hazard s t) := by
    rw [← hhit]
    exact (ENNReal.ofReal_toReal (measure_ne_top unitLaw A)).symm
  have hPc : unitLaw Aᶜ = ENNReal.ofReal (1 - hazard s t) := by
    have hreal : unitLaw.real Aᶜ = 1 - hazard s t := by rw [measureReal_compl hA, probReal_univ, hhit]
    rw [← hreal]
    exact (ENNReal.ofReal_toReal (measure_ne_top unitLaw Aᶜ)).symm
  have ha : Measurable (affineMark s t) := by unfold affineMark; fun_prop
  ext e he
  let L := (affineMark s t) ⁻¹' e
  let T := next ⁻¹' e
  have pre : (choose s t next) ⁻¹' e =
      (A ×ˢ (L ×ˢ univ)) ∪ (Aᶜ ×ˢ (univ ×ˢ T)) := by
    ext z
    by_cases h : z.1 ≤ hazard s t <;> simp [A, L, T, choose, h, lt_of_not_ge]
  have hd : Disjoint (A ×ˢ (L ×ˢ (univ : Set X))) (Aᶜ ×ˢ ((univ : Set ℝ) ×ˢ T)) :=
    disjoint_left.mpr fun _ h₁ h₂ => h₂.1 h₁.1
  rw [Measure.map_apply (measurable_choose s t hn) he, pre,
    measure_union hd (hA.compl.prod (MeasurableSet.univ.prod (hn he)))]
  simp only [Measure.prod_prod, measure_univ, mul_one, one_mul, add_apply,
    smul_apply, smul_eq_mul, hP, hPc, Measure.map_apply ha he, Measure.map_apply hn he, L, T]

/-- One step of the real row source is a mixture of fresh local and remaining-row laws.
This includes zero-width stretches at the unit endpoint. -/
theorem rowMark_law_cons (s t : ℝ) (ts : List ℝ) (hs : s ≤ 1) (hst : s ≤ t) (ht : t ≤ 1) :
    (seedLaw (t :: ts)).map (rowMark s (t :: ts)) =
      ENNReal.ofReal (hazard s t) • unitLaw.map (affineMark s t) +
      ENNReal.ofReal (1 - hazard s t) • (seedLaw ts).map (rowMark t ts) := by
  have hr : 0 ≤ hazard s t ∧ hazard s t ≤ 1 := by
    rcases hs.eq_or_lt with h | h
    · have ht' : t = 1 := le_antisymm ht (h ▸ hst)
      simp [h, ht', hazard]
    · exact hazard_range h hst ht
  exact choose_law _ s t (measurable_rowMark t ts) hr.1 hr.2

/-- Every finite schedule synthesizes a uniform mark on the initial residual interval.
If the last reached cutoff is one, the terminal tail has zero chance of being selected. -/
theorem rowMark_law (s : ℝ) (ts : List ℝ) (hs : s < 1) (hgrid : Valid s ts) :
    (seedLaw ts).map (rowMark s ts) = intervalLaw s 1 := by
  induction ts generalizing s with
  | nil => exact intervalLaw_affine hs
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hgrid
    change (unitLaw.prod (unitLaw.prod (seedLaw ts))).map (choose s t (rowMark t ts)) = _
    obtain ⟨hp, hp₁⟩ := hazard_range hs hst ht
    rw [choose_law _ s t (measurable_rowMark t ts) hp hp₁]
    have hband : ENNReal.ofReal (hazard s t) • unitLaw.map (affineMark s t) =
        ENNReal.ofReal (hazard s t) • intervalLaw s t := by
      rcases hst.eq_or_lt with h | h
      · simp [← h, hazard]
      · rw [show unitLaw.map (affineMark s t) = intervalLaw s t from intervalLaw_affine h]
    rw [hband, hazard_compl hs]
    rcases ht.eq_or_lt with h | h
    · subst t
      simp [hazard, (sub_pos.mpr hs).ne']
    · rw [ih t h tail]
      exact (intervalLaw_split hs hst ht).symm

/-- Completing independent row sources gives independent complete marks. -/
theorem completeTape_law (ι : Type*) [Fintype ι] (ts : List ℝ) (hgrid : Valid 0 ts) :
    (Measure.pi fun _ : ι => seedLaw ts).map (fun z i => rowMark 0 ts (z i)) =
      ChargedAccuracy.tapeLaw ι := by
  rw [Measure.pi_map_pi (fun _ => (measurable_rowMark 0 ts).aemeasurable)]
  simp only [rowMark_law 0 ts zero_lt_one hgrid, ChargedAccuracy.tapeLaw]

/-- Support of every primitive uniform used by a row, including its terminal completion. -/
def supported : (ts : List ℝ) → Set (Seed ts)
  | [] => (Ioc (0 : ℝ) 1 : Set ℝ)
  | _ :: ts => Ioc (0 : ℝ) 1 ×ˢ (Ioc (0 : ℝ) 1 ×ˢ supported ts)

theorem supported_measurable (ts : List ℝ) : MeasurableSet (supported ts) := by
  induction ts with
  | nil => exact (measurableSet_Ioc (a := (0 : ℝ)) (b := 1))
  | cons t ts ih => exact measurableSet_Ioc.prod (measurableSet_Ioc.prod ih)

theorem supported_probability (ts : List ℝ) : seedLaw ts (supported ts) = 1 := by
  have hu : unitLaw (Ioc 0 1) = 1 := by
    rw [intervalLaw_subinterval (by norm_num) le_rfl le_rfl]
    norm_num
  induction ts with
  | nil => exact hu
  | cons t ts ih =>
    change (unitLaw.prod (unitLaw.prod (seedLaw ts))) (Ioc 0 1 ×ˢ (Ioc 0 1 ×ˢ supported ts)) = 1
    rw [Measure.prod_prod, Measure.prod_prod, hu, ih, one_mul, one_mul]

private theorem affineMark_mem {s t w : ℝ} (hst : s < t) (hw : w ∈ Ioc 0 1) :
    affineMark s t w ∈ Ioc s t := by
  unfold affineMark
  constructor
  · exact lt_add_of_pos_right _ (mul_pos (sub_pos.mpr hst) hw.1)
  · have h := mul_le_mul_of_nonneg_left hw.2 (sub_nonneg.mpr hst.le)
    linarith

private theorem strict_of_hit {s t c : ℝ} (hst : s ≤ t) (hc : 0 < c) (hh : c ≤ hazard s t) :
    s < t := by
  rcases hst.eq_or_lt with h | h
  · simp [← h, hazard] at hh
    exact (not_le_of_gt hc hh).elim
  · exact h

private theorem lt_one_of_miss {s t c : ℝ} (hs : s < 1) (ht : t ≤ 1) (hc : c ≤ 1)
    (hm : ¬ c ≤ hazard s t) : t < 1 := by
  rcases ht.eq_or_lt with h | h
  · simp [h, hazard, (sub_pos.mpr hs).ne', hc] at hm
  · exact h

theorem rowMark_mem (s : ℝ) (ts : List ℝ) (hs : s < 1) (hgrid : Valid s ts)
    (z : Seed ts) (hz : z ∈ supported ts) : rowMark s ts z ∈ Ioc s 1 := by
  induction ts generalizing s with
  | nil => exact affineMark_mem hs hz
  | cons t ts ih =>
    obtain ⟨hst, ht, hg⟩ := hgrid
    change (if z.1 ≤ hazard s t then affineMark s t z.2.1 else rowMark t ts z.2.2) ∈ Ioc s 1
    split
    next h =>
      have hlocal := affineMark_mem (strict_of_hit hst hz.1.1 h) hz.2.1
      exact ⟨hlocal.1, hlocal.2.trans ht⟩
    next h =>
      have htail := ih t (lt_one_of_miss hs ht hz.1.2 h) hg z.2.2 hz.2.2
      exact ⟨hst.trans_lt htail.1, htail.2⟩

/-- Forward installation, keeping a hit's one local word at all later levels. -/
def rowViews (s : ℝ) : (ts : List ℝ) → Seed ts → List (Option ℝ)
  | [], _ => []
  | t :: ts, z =>
    if z.1 ≤ hazard s t
    then (t :: ts).map fun _ => some (affineMark s t z.2.1)
    else none :: rowViews t ts z.2.2

private theorem le_each_cutoff {s : ℝ} {ts : List ℝ} (hgrid : Valid s ts) (t : ℝ) (ht : t ∈ ts) :
    s ≤ t := by
  induction ts generalizing s with
  | nil => simp at ht
  | cons b bs ih =>
    obtain ⟨hsb, _, hb⟩ := hgrid
    rcases List.mem_cons.mp ht with h | h
    · simpa [h] using hsb
    · exact hsb.trans (ih hb h)

/-- The entire sequence of paid values derived from the raw coins is the sequence of
complete-tape projections. Thus the first-entry band fixes one word for every later test. -/
theorem rowViews_eq_projections (s : ℝ) (ts : List ℝ) (hs : s < 1) (hgrid : Valid s ts)
    (z : Seed ts) (hz : z ∈ supported ts) :
    rowViews s ts z = ts.map (fun t => if rowMark s ts z ≤ t then some (rowMark s ts z) else none) := by
  induction ts generalizing s with
  | nil => rfl
  | cons t ts ih =>
    obtain ⟨hst, ht, hg⟩ := hgrid
    by_cases hit : z.1 ≤ hazard s t
    · simp only [rowViews, rowMark, choose, hit, ↓reduceIte]
      apply List.map_congr_left
      intro l hl
      have hlocal := affineMark_mem (strict_of_hit hst hz.1.1 hit) hz.2.1
      have htl : t ≤ l := by
        rcases List.mem_cons.mp hl with h | h
        · exact h.ge
        · exact le_each_cutoff hg _ h
      rw [ite_eq_left (hlocal.2.trans htl)]
    · have ht' := lt_one_of_miss hs ht hz.1.2 hit
      have htail := (rowMark_mem t ts ht' hg z.2.2 hz.2.2).1
      simp only [rowViews, rowMark, choose, hit, ↓reduceIte, List.map_cons, not_le.mpr htail]
      exact congrArg (List.cons none) (ih t ht' hg z.2.2 hz.2.2)

/-- Independent row primitives give this simultaneous identity at every row and level. -/
theorem allViews_eq_projections (ι : Type*) [Fintype ι] (ts : List ℝ) (hgrid : Valid 0 ts) :
    ∀ᵐ z ∂Measure.pi (fun _ : ι => seedLaw ts), ∀ i,
      rowViews 0 ts (z i) = ts.map (fun t =>
        if rowMark 0 ts (z i) ≤ t then some (rowMark 0 ts (z i)) else none) := by
  have hsup : (univ.pi fun _ : ι => supported ts) ∈ ae (Measure.pi fun _ : ι => seedLaw ts) := by
    apply (mem_ae_iff_prob_eq_one (MeasurableSet.univ_pi fun _ => supported_measurable ts)).2
    simp [Measure.pi_pi, supported_probability]
  filter_upwards [hsup] with z hz
  exact fun i => rowViews_eq_projections 0 ts zero_lt_one hgrid (z i) (hz i (mem_univ i))

/-- Measurable events of a complete tape have identical probabilities under both constructions. -/
theorem completeTape_event (ι : Type*) [Fintype ι] (ts : List ℝ) (hgrid : Valid 0 ts)
    (event : Set (ι → ℝ)) (he : MeasurableSet event) :
    (Measure.pi fun _ : ι => seedLaw ts) ((fun z i => rowMark 0 ts (z i)) ⁻¹' event) =
      ChargedAccuracy.tapeLaw ι event := by
  rw [← completeTape_law ι ts hgrid]
  exact (Measure.map_apply (measurable_pi_iff.2 fun i =>
    (measurable_rowMark 0 ts).comp (measurable_pi_apply i)) he).symm

open ChargedDiscovery in
/-- A joint event of a funded streaming run, including adaptive stops and unfinished bands,
has its full-tape probability. The event hypothesis is measurability on the complete tape. -/
theorem stream_event_probability {Level State Reply : Type*} (n cap : ℕ) (ts : List ℝ)
    (hgrid : Valid 0 ts) (levels : List Level) (state : State)
    (hit : (Fin n → ℝ) → Level → ℕ → Bool)
    (control : (Fin n → ℝ) → PaidControl Level State Reply)
    (hnest : ∀ u, Nested (hit u) (fun _ => false) levels)
    (event : Run Level Reply → Prop)
    (he : MeasurableSet {u | event (runFull n cap (hit u) (control u) levels state (fun _ => false))}) :
    (Measure.pi fun _ : Fin n => seedLaw ts)
      {z | let u i := rowMark 0 ts (z i)
           event (runStream n cap (coupledDraw n (hit u)) (control u) levels state []).1} =
      ChargedAccuracy.tapeLaw (Fin n)
        {u | event (runFull n cap (hit u) (control u) levels state (fun _ => false))} := by
  have heq (u : Fin n → ℝ) :
      (runStream n cap (coupledDraw n (hit u)) (control u) levels state []).1 =
        runFull n cap (hit u) (control u) levels state (fun _ => false) := by
    simpa using stream_run_eq n cap (hit u) (control u) levels state (fun _ => false) (hnest u)
  simp only [heq]
  exact completeTape_event (Fin n) ts hgrid _ he

end
end KVReads.SharedMarks.ChargedBandLaw
