module

public import KVReads.SharedMarks.ChargedExpTaylor
public import Mathlib.Data.Rat.Floor

/-! A directed dyadic exponential primitive from the signed score numerator to
integer endpoints. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedExp

structure Interval where
  lowerNumerator : ℤ
  upperNumerator : ℤ
  fractionalBits : ℕ
  deriving DecidableEq, Repr

def Interval.lower (v : Interval) : ℚ := (v.lowerNumerator : ℚ) / 2^v.fractionalBits

def Interval.upper (v : Interval) : ℚ := (v.upperNumerator : ℚ) / 2^v.fractionalBits

/-- Both analytic errors together cost two units at the final output precision.
Directed integer divisions give exact floor and ceiling. -/
def roundOut (s : Accumulator) (r : ℕ) : Interval :=
  let scaled := s.numerator * (2:ℤ)^(r+3)
  ⟨scaled / (s.denominator:ℤ) - 2, -((-scaled)/(s.denominator:ℤ)) + 2, r+3⟩

theorem roundOut_fields (s : Accumulator) (r : ℕ) :
    (roundOut s r).lowerNumerator = ⌊s.value*(2:ℚ)^(r+3)⌋ - 2 ∧
    (roundOut s r).upperNumerator = ⌈s.value*(2:ℚ)^(r+3)⌉ + 2 := by
  have hv : s.value*(2:ℚ)^(r+3) =
      ((s.numerator*(2:ℤ)^(r+3):ℤ):ℚ) / s.denominator := by
    simp only [Accumulator.value, Int.cast_mul, Int.cast_pow, Int.cast_ofNat]; ring
  simp only [roundOut, hv, Rat.floor_intCast_div_natCast, Rat.ceil_intCast_div_natCast, and_self]

theorem roundOut_sound (s : Accumulator) (r : ℕ) (y : ℝ)
    (he : |(s.value:ℝ)-y| ≤ 2 / 2^(r+3)) :
    ((roundOut s r).lower : ℝ) ≤ y ∧ y ≤ ((roundOut s r).upper : ℝ) ∧
      (roundOut s r).upper - (roundOut s r).lower ≤ (1:ℚ)/2^r := by
  let P : ℚ := s.value * 2^(r+3)
  have h := roundOut_fields s r
  have hP : (P:ℝ) = (s.value:ℝ)*2^(r+3) := by simp [P]
  have hl : (⌊P⌋ : ℝ) ≤ P := by exact_mod_cast Int.floor_le P
  have hu : (P:ℝ) ≤ (⌈P⌉ : ℝ) := by exact_mod_cast Int.le_ceil P
  have hp : (0:ℝ) < 2^(r+3) := by positivity
  have he1 : ((s.value:ℝ)-y)*2^(r+3) ≤ 2 := (le_div_iff₀ hp).mp (abs_le.mp he).2
  have he2 : (y-(s.value:ℝ))*2^(r+3) ≤ 2 := (le_div_iff₀ hp).mp (by linarith [(abs_le.mp he).1])
  rw [hP] at hl hu
  simp only [Interval.lower, Interval.upper, Rat.cast_div, Rat.cast_intCast, Rat.cast_pow,
    Rat.cast_ofNat, Rat.cast_add, Rat.cast_sub, h.1, h.2, Int.cast_sub, Int.cast_add, Int.cast_ofNat]
  change ((⌊P⌋:ℝ)-2)/2^(r+3) ≤ y ∧ y ≤ ((⌈P⌉:ℝ)+2)/2^(r+3) ∧
    ((⌈P⌉:ℚ)+2)/2^(r+3) - ((⌊P⌋:ℚ)-2)/2^(r+3) ≤ 1/2^r
  refine ⟨(div_le_iff₀ hp).mpr (by nlinarith only [hl, he1]),
    (le_div_iff₀ hp).mpr (by nlinarith only [hu, he2]), ?_⟩
  have hg : (⌈P⌉ : ℚ) ≤ (⌊P⌋:ℚ)+1 := by exact_mod_cast Int.ceil_le_floor_add_one P
  rw [← sub_div, div_le_div_iff₀ (by positivity) (by positivity), pow_add]
  nlinarith [show (0:ℚ) ≤ 2^r by positivity, mul_le_mul_of_nonneg_right hg
    (by positivity : (0:ℚ) ≤ 2^r)]

def polynomial (c : Dyadic) (d C r : ℕ) : Accumulator :=
  let x := midpoint c d (precision c C r)
  evaluate x.numerator (2^x.fractionalBits) (degree C r)

def enclosure (c : Dyadic) (d C r : ℕ) : Interval := roundOut (polynomial c d C r) r

/-- The rational state computed at the dyadic midpoint approximates the trans-
cendental weight. The first error is the score perturbation and the second is
the Taylor tail. -/
theorem polynomial_sound (c : Dyadic) (d C r : ℕ) (hd : 0 < d)
    (hC : |score c d|+1 ≤ C) :
    |((polynomial c d C r).value : ℝ)-Real.exp (score c d)| ≤ 2/2^(r+3) := by
  let m := midpoint c d (precision c C r)
  let x : ℝ := m.value
  have hprec : |x-score c d| ≤ 1/2^(r+2*C+3) := midpoint_precision c d C r hd
  have hx : |x| ≤ C := by
    have htriangle := abs_add_le (x-score c d) (score c d)
    rw [sub_add_cancel] at htriangle
    have hunit : (1:ℝ) / 2^(r+2*C+3) ≤ 1 :=
      div_le_one_of_le₀ (one_le_pow₀ (by norm_num)) (by positivity)
    linarith
  have h1 := score_perturbation C r ((le_abs_self x).trans hx)
    ((le_abs_self (score c d)).trans (by linarith)) hprec
  have h2 := polynomial_error x C r hx
  have he : ((polynomial c d C r).value : ℝ) =
      ∑ j ∈ Finset.range (degree C r+1), x^j/j.factorial := by
    have hq := evaluate_exact m.numerator (b:=2^m.fractionalBits) (by positivity) (degree C r)
    change (((evaluate m.numerator (2^m.fractionalBits) (degree C r)).value : ℚ) : ℝ) = _
    rw [hq]
    push_cast
    simp [x, Dyadic.value]
  rw [he]
  have hh := abs_sub_le (∑ j ∈ Finset.range (degree C r+1), x^j/j.factorial)
    (Real.exp x) (Real.exp (score c d))
  rw [abs_sub_comm (Real.exp x)] at h2
  exact (hh.trans (add_le_add h2 h1)).trans_eq (by ring)

/-- Executable directed enclosure, for every requested fractional precision. -/
theorem enclosure_sound (c : Dyadic) (d C r : ℕ) (hd : 0 < d) (hC : |score c d|+1 ≤ C) :
    ((enclosure c d C r).lower : ℝ) ≤ Real.exp (score c d) ∧
    Real.exp (score c d) ≤ ((enclosure c d C r).upper : ℝ) ∧
    (enclosure c d C r).upper - (enclosure c d C r).lower ≤ (1:ℚ)/2^r :=
  roundOut_sound _ _ _ (polynomial_sound c d C r hd hC)

theorem enclosure_positive_upper (c : Dyadic) (d C r : ℕ) (hd : 0 < d) (hC : |score c d|+1 ≤ C) :
    0 < (enclosure c d C r).upper := by
  exact_mod_cast (Real.exp_pos _).trans_le (enclosure_sound c d C r hd hC).2.1


/-- A single integer-computable precision works for every row at a fixed paid
lower endpoint, including a rational endpoint with a nontrivial numerator. -/
def densePrecision (a : ℚ) : ℕ := a.den.size + 10

theorem densePrecision_spec {a : ℚ} (ha : 0 < a) :
    (1:ℚ)/2^densePrecision a ≤ a/1024 := by
  have hd : (0:ℚ) < a.den := by exact_mod_cast a.pos
  have hnum : (1:ℚ) ≤ a.num := by exact_mod_cast (show (1:ℤ) ≤ a.num by
    have := Rat.num_pos.mpr ha; omega)
  have h1 : (1:ℚ)/a.den ≤ a := by
    conv_rhs => rw [← a.num_div_den]
    exact div_le_div_of_nonneg_right hnum hd.le
  have hb : (a.den:ℚ) ≤ 2^a.den.size := by exact_mod_cast (Nat.lt_size_self a.den).le
  have h2 := one_div_le_one_div_of_le hd hb
  calc
    _ = ((1:ℚ)/2^a.den.size)/1024 := by simp [densePrecision, pow_add]; ring
    _ ≤ _ := div_le_div_of_nonneg_right (h2.trans h1) (by norm_num)

/-- Zero shifted scores are assigned the exact unit weight. All remaining
weights use the positive upper endpoint on the common head grid. -/
def denseWeight (c : Dyadic) (d C : ℕ) (a : ℚ) : ℚ :=
  if c.numerator = 0 then 1 else (enclosure c d C (densePrecision a)).upper

theorem denseWeight_zero (c : Dyadic) (d C : ℕ) (a : ℚ) (h : c.numerator = 0) :
    denseWeight c d C a = 1 := by simp [denseWeight, h]

theorem denseWeight_grid (c : Dyadic) (d C : ℕ) (a : ℚ) :
    ∃ z : ℤ, denseWeight c d C a = (z:ℚ)/2^(densePrecision a+3) := by
  by_cases h : c.numerator = 0
  · refine ⟨(2:ℤ)^(densePrecision a+3), ?_⟩
    simp [denseWeight, h]
  · exact ⟨(enclosure c d C (densePrecision a)).upperNumerator, by
      simp only [denseWeight, h, ↓reduceIte]; rfl⟩

theorem denseWeight_sound (c : Dyadic) (d C : ℕ) (a : ℚ) (ha : 0 < a)
    (hd : 0 < d) (hC : |score c d|+1 ≤ C) :
    0 < denseWeight c d C a ∧ |(denseWeight c d C a : ℝ)-Real.exp (score c d)| ≤ (a:ℝ)/1024 := by
  by_cases hz : c.numerator = 0
  · simp [denseWeight, hz, score, Dyadic.value]
    exact div_nonneg (Rat.cast_nonneg.mpr ha.le) (by norm_num)
  · simp only [denseWeight, hz, ↓reduceIte]
    obtain ⟨hl, hu, hw⟩ := enclosure_sound c d C (densePrecision a) hd hC
    have hh : (((enclosure c d C (densePrecision a)).upper:ℝ) -
       ((enclosure c d C (densePrecision a)).lower:ℝ)) ≤ (a:ℝ)/1024 := by
      exact_mod_cast hw.trans (densePrecision_spec ha)
    exact ⟨enclosure_positive_upper c d C _ hd hC, by rw [abs_of_nonneg (sub_nonneg.mpr hu)]; linarith⟩

/-- A fixed-format initial precision suffices to make the lower endpoint positive. -/
theorem positive_initial_lower (c : Dyadic) (d C : ℕ) (hd : 0 < d) (hC : |score c d|+1 ≤ C) :
    0 < (enclosure c d C (2*C+1)).lower := by
  obtain ⟨_, hu, hw⟩ := enclosure_sound c d C (2*C+1) hd hC
  have he : (1:ℝ)/2^(2*C) ≤ Real.exp (score c d) := by
    apply (one_div_le_one_div_of_le (Real.exp_pos _) (exp_bound_C C)).trans
    rw [one_div, ← Real.exp_neg]
    exact Real.exp_le_exp.mpr (by linarith [(abs_le.mp (show |score c d| ≤ (C:ℝ) by linarith)).1])
  have hstep : (1:ℝ)/2^(2*C+1) < 1/2^(2*C) := by
    apply one_div_lt_one_div_of_lt (by positivity)
    rw [pow_succ]
    linarith [show (0:ℝ) < 2^(2*C) by positivity]
  have hw' : (((enclosure c d C (2*C+1)).upper:ℝ) - ((enclosure c d C (2*C+1)).lower:ℝ)) ≤
      1/2^(2*C+1) := by
    have hh := (Rat.cast_le (K := ℝ)).mpr hw
    push_cast at hh
    exact hh
  exact_mod_cast (show (0:ℝ) < (enclosure c d C (2*C+1)).lower by linarith)

/-- An affine shared-mark cut evaluated with the grid's scale bound 0 ≤ u ≤ 2^h. -/
def scaledWindow (c : Dyadic) (d C r h : ℕ) (u offset : ℚ) : ℚ × ℚ :=
  let v := enclosure c d C (r+h)
  (u*v.lower-offset, u*v.upper-offset)

theorem scaledWindow_sound (c : Dyadic) (d C r h : ℕ) (u offset : ℚ) (hd : 0 < d)
    (hC : |score c d|+1 ≤ C) (hu : 0 ≤ u) (hub : u ≤ 2^h) :
    ((scaledWindow c d C r h u offset).1 : ℝ) ≤ (u:ℝ)*Real.exp (score c d) - offset ∧
    (u:ℝ)*Real.exp (score c d) - offset ≤ ((scaledWindow c d C r h u offset).2 : ℝ) ∧
    (scaledWindow c d C r h u offset).2 - (scaledWindow c d C r h u offset).1 ≤ (1:ℚ)/2^r := by
  obtain ⟨hl, hv, hw⟩ := enclosure_sound c d C (r+h) hd hC
  have hu' : (0:ℝ) ≤ u := by exact_mod_cast hu
  simp only [scaledWindow, Rat.cast_sub, Rat.cast_mul]
  refine ⟨sub_le_sub_right (mul_le_mul_of_nonneg_left hl hu') _,
    sub_le_sub_right (mul_le_mul_of_nonneg_left hv hu') _, ?_⟩
  calc
    _ = u*((enclosure c d C (r+h)).upper - (enclosure c d C (r+h)).lower) := by ring
    _ ≤ u*((1:ℚ)/2^(r+h)) := mul_le_mul_of_nonneg_left hw hu
    _ ≤ 2^h*((1:ℚ)/2^(r+h)) := mul_le_mul_of_nonneg_right hub (by positivity)
    _ = _ := by rw [pow_add]; field_simp

end KVReads.SharedMarks.ChargedExp
