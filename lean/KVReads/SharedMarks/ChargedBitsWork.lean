module

public import KVReads.SharedMarks.ChargedBits
public import Mathlib.MeasureTheory.Function.Floor
public import Mathlib.MeasureTheory.Integral.Lebesgue.Add

/-! # Executed gap comparisons and expected refinement work

The metered stage computes each directed survival enclosure once. The fair
stream supplies one additional bit per retry. Integrating the indicators of
the actual reached retries accounts for stopping at the first definite answer.
-/

@[expose] public section

open Set MeasureTheory
open scoped ENNReal NNReal

namespace KVReads.SharedMarks.ChargedBits

structure Meter where
  answer : Option ℕ
  tests : ℕ
  products : ℕ
  deriving Repr

/-- Report the number of rounded products used by the power comparison. -/
def meteredTest (b : ℕ) (j : ℤ) (q : ℚ) (m k : ℕ) : Option Bool × ℕ :=
  if k ≤ m then
    let (box, count) := powerBox b (roundBox b q q) (addressBits k) k
    (certify (cellBox b j) box, count)
  else (some false, 0)

private theorem meteredTest_answer (b : ℕ) (j : ℤ) (q : ℚ) (m k : ℕ) :
    (meteredTest b j q m k).1 = gapTest b j q m k := by
  by_cases h : k ≤ m <;> simp [meteredTest, gapTest, h, survivalBox]

private theorem meteredTest_count (b : ℕ) (j : ℤ) (q : ℚ) (m k : ℕ) :
    (meteredTest b j q m k).2 ≤ 2 * addressBits m := by
  by_cases h : k ≤ m
  · simpa [meteredTest, h, addressBits] using (powerBox_count b (roundBox b q q) (addressBits k) k).trans
      (Nat.mul_le_mul_left 2 (Nat.clog_mono_right 2 (Nat.succ_le_succ h)))
  · simp [meteredTest, h]

def meteredSearch (test : ℕ → Option Bool × ℕ) : ℕ → ℕ → Meter
  | 0, lo => ⟨some lo, 0, 0⟩
  | d + 1, lo =>
    let mid := lo + 2^d
    let (bit, productCount) := test mid
    match bit with
    | none => ⟨none, 1, productCount⟩
    | some v =>
      let tail := meteredSearch test d (if v then mid else lo)
      ⟨tail.answer, tail.tests+1, productCount+tail.products⟩

theorem meteredSearch_spec (test : ℕ → Option Bool × ℕ) (maxProducts : ℕ)
    (hc : ∀ k, (test k).2 ≤ maxProducts) (d lo : ℕ) :
    let out := meteredSearch test d lo
    out.answer = stageSearch (fun k => (test k).1) d lo ∧
    out.tests ≤ d ∧ out.products ≤ d * maxProducts := by
  induction d generalizing lo with
  | zero => simp [meteredSearch, stageSearch]
  | succ d ih =>
    let mid := lo + 2^d
    have h := hc mid
    cases ht : (test mid).1 with
    | none =>
      dsimp only [mid] at ht h
      simp [meteredSearch, stageSearch, ht, Nat.succ_mul]
      omega
    | some v =>
      have htail := ih (if v then mid else lo)
      dsimp only [mid] at ht h htail
      simp only [meteredSearch, stageSearch, ht, Nat.succ_mul]
      exact ⟨htail.1, Nat.succ_le_succ htail.2.1, by omega⟩

def meteredStage (q : ℚ) (m b : ℕ) (j : ℤ) : Meter :=
  meteredSearch (meteredTest b j q m) (addressBits m) 0

theorem meteredStage_spec (q : ℚ) (m b : ℕ) (j : ℤ) :
    let out := meteredStage q m b j
    out.answer = gapStage q m b j ∧ out.tests ≤ addressBits m ∧
      out.products ≤ addressBits m * (2 * addressBits m) := by
  simpa only [meteredStage, meteredTest_answer, gapStage] using
    meteredSearch_spec (meteredTest b j q m) (2 * addressBits m)
      (meteredTest_count b j q m) (addressBits m) 0

/-- The next retry runs only if *all* earlier precisions left an ambiguity. -/
def retryEvent {Ω : Type*} (ambiguous : ℕ → Set Ω) (r : ℕ) : Set Ω :=
  ⋂ k : Fin (r+1), ambiguous k.val

private theorem retry_subset {Ω : Type*} (ambiguous : ℕ → Set Ω) (r : ℕ) :
    retryEvent ambiguous r ⊆ ambiguous r :=
  iInter_subset (fun i : Fin (r+1) => ambiguous i.val) ⟨r,Nat.lt_succ_self r⟩

/-- `fee r` is the bit tariff of continuing after `r` refinements. -/
noncomputable def retryWork {Ω : Type*} (ambiguous : ℕ → Set Ω) (fee : ℕ → ℝ≥0∞) (w : Ω) :
    ℝ≥0∞ := ∑' r, (retryEvent ambiguous r).indicator (fun _ => fee r) w

theorem expected_retryWork {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    (ambiguous : ℕ → Set Ω) (fee : ℕ → ℝ≥0∞)
    (hm : ∀ r, MeasurableSet (ambiguous r)) :
    ∫⁻ w, retryWork ambiguous fee w ∂μ ≤ ∑' r, fee r * μ (ambiguous r) := by
  have hmeas r : MeasurableSet (retryEvent ambiguous r) := MeasurableSet.iInter fun i => hm i.val
  rw [show (fun w => retryWork ambiguous fee w) =
    fun w => ∑' r, (retryEvent ambiguous r).indicator (fun _ => fee r) w from rfl,
    lintegral_tsum fun i => (measurable_const.indicator (hmeas i)).aemeasurable]
  exact tsum_le_tsum fun r => (lintegral_indicator_const_le _ _).trans
    (mul_le_mul_right (measure_mono (retry_subset _ _)) _)

private theorem measurable_prefix (b : ℕ) : Measurable (prefixWord b) := by
  unfold prefixWord
  fun_prop

theorem measurable_prefix_event (b : ℕ) (recognize : ℤ → Prop) :
    MeasurableSet {w | recognize (prefixWord b w)} :=
  (measurable_prefix b) (MeasurableSet.of_discrete (s := {j | recognize j}))

/-- The finite constant in the polynomially weighted geometric series. -/
noncomputable def geometricMoment (d : ℕ) : ℝ :=
  ∑' r : ℕ, (1 + (r:ℝ))^d * (1/2:ℝ)^r

private theorem geometricMoment_summable (d : ℕ) :
    Summable fun r : ℕ => (1 + (r:ℝ))^d * (1/2:ℝ)^r := by
  have h := summable_pow_mul_geometric_of_norm_lt_one d (r := (1/2:ℝ)) (by norm_num)
  have hshift := ((summable_nat_add_iff 1).mpr h).mul_left 2
  convert hshift using 1
  ext r
  push_cast
  rw [pow_succ]
  ring

/-- A per-stage polynomial in starting width plus extra precision integrates
to a fixed polynomial in the starting width. The constant depends on degree. -/
theorem expected_polynomial_retry {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    (E : ℕ → Set Ω) (hm : ∀ r, MeasurableSet (E r)) {C a : ℝ} (hC : 0 ≤ C) (ha : 1 ≤ a)
    (hprob : ∀ r, μ (E r) ≤ ENNReal.ofReal (C * (1/2:ℝ)^r)) (d : ℕ) :
    (∫⁻ w, retryWork E (fun r => ENNReal.ofReal ((a+r)^d)) w ∂μ) ≤
      ENNReal.ofReal (a^d * C * geometricMoment d) := by
  apply (expected_retryWork μ E _ hm).trans
  calc
    _ ≤ ∑' r : ℕ, ENNReal.ofReal (a^d*C*((1+(r:ℝ))^d*(1/2:ℝ)^r)) := by
      apply tsum_le_tsum
      intro r
      refine (mul_le_mul_right (hprob r) _).trans ?_
      rw [← ENNReal.ofReal_mul (by positivity : 0 ≤ (a + (r:ℝ))^d)]
      apply ENNReal.ofReal_le_ofReal
      have hbase : a + r ≤ a*(1+r) := by nlinarith [mul_nonneg (sub_nonneg.mpr ha) (show 0 ≤ (r:ℝ) by positivity)]
      have hp := pow_le_pow_left₀ (show 0 ≤ a+(r:ℝ) by positivity) hbase d
      rw [mul_pow] at hp
      calc
        _ ≤ (a^d * (1+(r:ℝ))^d) * (C * (1/2:ℝ)^r) := mul_le_mul_of_nonneg_right hp (by positivity)
        _ = _ := by ring
    _ = _ := by
      rw [← ENNReal.ofReal_tsum_of_nonneg (by intro r; positivity)
        ((geometricMoment_summable d).mul_left (a^d*C)), tsum_mul_left, geometricMoment]

/-- Failure to resolve any stage has probability zero under a geometric tail. -/
theorem ae_resolves {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) (E : ℕ → Set Ω)
    (C : ℝ≥0) (h : ∀ r, μ (E r) ≤ (C:ℝ≥0∞) * (2:ℝ≥0∞)⁻¹^r) :
    ∀ᵐ w ∂μ, ∃ r, w ∉ E r := by
  rw [ae_iff]
  apply ENNReal.eq_zero_of_le_mul_pow (ε := C) (r := (2:ℝ≥0∞)⁻¹) (by norm_num)
  intro r
  apply (measure_mono (t := E r) ?_).trans (h r)
  intro w hw
  change ¬ (∃ i, w ∉ E i) at hw
  exact Classical.not_not.mp fun hm => hw ⟨r,hm⟩

/-- Expected *additional* fair bits at a gap request. The first precision
costs `2 * addressBits n + 5` bits. -/
theorem expected_gap_extra_bits {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) {m n : ℕ} (hm : m ≤ n) :
    let E r := {w | gapStage q m (2*addressBits n+5+r) (prefixWord (2*addressBits n+5+r) w) = none}
    (∫⁻ w, retryWork E (fun _ => 1) w ∂intervalLaw 0 1) ≤ ENNReal.ofReal (1/2:ℝ) := by
  dsimp only
  apply (expected_retryWork (intervalLaw 0 1) _ (fun _ => 1) (fun r =>
    measurable_prefix_event (2*addressBits n+5+r) (fun j => gapStage q m (2*addressBits n+5+r) j = none))).trans
  calc
    _ ≤ ∑' r : ℕ, ENNReal.ofReal ((1/4:ℝ)*(1/2:ℝ)^r) := by
      apply tsum_le_tsum
      intro r
      simp only [one_mul]
      convert gap_extra_tail h₀ h₁ hm r using 2
      simp [one_div, inv_pow, mul_comm]
    _ = _ := by
      rw [← ENNReal.ofReal_tsum_of_nonneg (by intro; positivity)
        ((summable_geometric_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)).mul_left (1/4)),
        tsum_mul_left, tsum_geometric_of_lt_one (by norm_num) (by norm_num)]
      norm_num

end KVReads.SharedMarks.ChargedBits
