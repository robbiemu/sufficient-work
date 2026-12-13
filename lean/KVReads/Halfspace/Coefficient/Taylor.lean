module

public import KVReads.SharedMarks.ChargedExpTaylor
public import Mathlib.Data.Rat.Floor

/-!
# The odd Taylor partial sum

The coefficient routine works at a nonnegative argument at most one. Pair
successive terms to sandwich the exponential, then apply the sandwich to the
integer polynomial evaluator already used by the charged BF16 reader.
-/

@[expose] public section

namespace KVReads.Halfspace.Coefficient

open Filter KVReads.SharedMarks.ChargedExp

private noncomputable def series (t : ℝ) (n : ℕ) :=
  ∑ j ∈ Finset.range n, (-t)^j / j.factorial

private theorem series_limit (t : ℝ) {f : ℕ → ℕ} (hf : ∀ i, i ≤ f i) :
    Tendsto (fun i => series t (f i)) atTop (nhds (Real.exp (-t))) := by
  rw [Real.exp_eq_exp_ℝ]
  exact (NormedSpace.expSeries_div_hasSum_exp (-t)).tendsto_sum_nat.comp
    (tendsto_atTop_mono hf tendsto_id)

private theorem series_pair (t : ℝ) (n : ℕ) :
    series t (n+2) = series t n + (-t)^n / n.factorial * (1 - t / (n+1:ℝ)) := by
  unfold series
  rw [Finset.sum_range_succ, Finset.sum_range_succ, pow_succ, Nat.factorial_succ]
  push_cast
  rw [div_mul_eq_div_div]
  ring

private theorem series_bounds {t : ℝ} (ht : 0 ≤ t) (h1 : t ≤ 1) (r : ℕ) :
    0 ≤ series t (2*r) ∧ series t (2*r) ≤ Real.exp (-t) ∧
      Real.exp (-t) ≤ series t (2*r+1) := by
  have gap (i : ℕ) : 0 ≤ 1 - t / (i+1:ℝ) :=
    sub_nonneg.mpr (div_le_one_of_le₀ (by linarith [(Nat.cast_nonneg (α := ℝ) i)]) (by positivity))
  have even : Monotone (fun i => series t (2*i)) := by
    refine monotone_nat_of_le_succ fun i => ?_
    rw [Nat.mul_succ, series_pair, pow_mul]
    exact le_add_of_nonneg_right (mul_nonneg (by positivity) (gap _))
  have odd : Antitone (fun i => series t (2*i+1)) := by
    refine antitone_nat_of_succ_le fun i => ?_
    rw [show 2*(i+1)+1 = 2*i+1+2 by omega, series_pair, pow_succ, pow_mul]
    exact add_le_of_nonpos_right (mul_nonpos_of_nonpos_of_nonneg
      (div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
        (by positivity) (neg_nonpos.mpr ht)) (by positivity)) (gap _))
  refine ⟨by simpa [series] using even (Nat.zero_le r), ?_, ?_⟩
  · exact ge_of_tendsto' (series_limit t (f := fun i => 2*(r+i)) (by intro i; omega))
      (fun i => even (Nat.le_add_right r i))
  · exact le_of_tendsto' (series_limit t (f := fun i => 2*(r+i)+1) (by intro i; omega))
      (fun i => odd (Nat.le_add_right r i))

/-- The least odd degree at least the requested grid precision. -/
def oddDegree (b : ℕ) : ℕ := 2*(b/2)+1

theorem oddDegree_bounds (b : ℕ) : b ≤ oddDegree b ∧ oddDegree b ≤ b+1 := by
  unfold oddDegree
  omega

private theorem series_error {t : ℝ} (ht : 0 ≤ t) (h1 : t ≤ 1) (b : ℕ) :
    0 ≤ series t (oddDegree b + 1) ∧ series t (oddDegree b + 1) ≤ Real.exp (-t) ∧
    Real.exp (-t) - series t (oddDegree b + 1) ≤ 1 / 2^b := by
  have h := series_bounds ht h1 (b/2+1)
  rw [show 2*(b/2+1) = oddDegree b + 1 by unfold oddDegree; omega] at h
  refine ⟨h.1, h.2.1, (sub_le_sub h.2.2 (le_refl (series t (oddDegree b + 1)))).trans ?_⟩
  unfold series
  rw [Finset.sum_range_succ, add_sub_cancel_left]
  have hp : (-t)^(oddDegree b+1) ≤ 1 := by
    refine (le_abs_self _).trans ?_
    rw [abs_pow, abs_neg, abs_of_nonneg ht]
    exact pow_le_one₀ ht h1
  have hf : 2^b ≤ (oddDegree b + 1).factorial := by
    have hfac := Nat.factorial_mul_pow_le_factorial (m := 1) (n := oddDegree b)
    simpa [Nat.add_comm 1] using
      (show 2^b ≤ (1 + oddDegree b).factorial from
        (Nat.pow_le_pow_right (by decide : 0 < 2) (oddDegree_bounds b).1).trans
          (by simpa using hfac))
  exact div_le_div₀ (by norm_num) hp (by positivity) (by exact_mod_cast hf)

/-- Exact downward integer grid conversion, including an exact grid point. -/
def down (s : Accumulator) (b : ℕ) : ℕ :=
  (s.numerator * (2:ℤ)^b / s.denominator).toNat

theorem down_bounds (s : Accumulator) (b : ℕ) (hs : 0 ≤ (s.value : ℝ)) :
    (down s b : ℝ) / 2^b ≤ s.value ∧ (s.value : ℝ) - (down s b : ℝ) / 2^b ≤ 1 / 2^b := by
  let q : ℚ := s.value * 2^b
  have he : q = ((s.numerator * (2:ℤ)^b : ℤ) : ℚ) / s.denominator := by
    simp [q, Accumulator.value]
    ring
  have hq : (q:ℝ) = (s.value:ℝ) * 2^b := by simp [q]
  have h0 : 0 ≤ q := by exact_mod_cast (show (0:ℝ) ≤ q by rw [hq]; positivity)
  have hz : (down s b : ℤ) = ⌊q⌋ := by
    have heq : down s b = ⌊q⌋.toNat := by rw [he, Rat.floor_intCast_div_natCast]; rfl
    rw [heq, Int.toNat_of_nonneg (Int.floor_nonneg.mpr h0)]
  have lo : (down s b:ℝ) ≤ q := by
    exact_mod_cast (show (down s b:ℤ) ≤ (q:ℚ) from by rw [hz]; exact Int.floor_le _)
  have hi : (q:ℝ) < (down s b:ℝ) + 1 := by
    exact_mod_cast (show (q:ℚ) < ((down s b:ℤ):ℚ) + 1 from by rw [hz]; exact Int.lt_floor_add_one _)
  rw [hq] at lo hi
  refine ⟨(div_le_iff₀ (by positivity)).mpr lo, ?_⟩
  rw [sub_le_iff_le_add, ← add_div, le_div_iff₀ (by positivity)]
  linarith

def polynomial (j b : ℕ) : Accumulator := evaluate (-(j:ℤ)) (2^b) (oddDegree b)

theorem polynomial_sound {j b : ℕ} (hj : (j:ℝ) / 2^b ≤ 1) :
    let x := (down (polynomial j b) b : ℝ) / 2^b
    let y := Real.exp (-(j:ℝ) / 2^b)
    x ≤ y ∧ y - x ≤ 2 / 2^b := by
  have h : ((polynomial j b).value : ℝ) = series (j / 2^b) (oddDegree b+1) := by
    unfold polynomial series
    rw [evaluate_exact _ (by positivity)]
    push_cast
    simp only [neg_div]
  have hs := series_error (by positivity) hj b
  rw [← h] at hs
  have hr := down_bounds (polynomial j b) b hs.1
  dsimp only
  rw [neg_div]
  refine ⟨hr.1.trans hs.2.1, ?_⟩
  have pair := add_le_add hs.2.2 hr.2
  rw [sub_add_sub_cancel, ← add_div, one_add_one_eq_two] at pair
  exact pair

end KVReads.Halfspace.Coefficient
