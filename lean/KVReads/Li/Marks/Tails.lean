module

public import KVReads.Li.Marks.Attempt

/-!
# A precision tail covering every possible request

The next suffix length is data dependent. Instead of conditioning on it,
we use one event per gap stream covering every possible suffix. Three
extra address widths leave a quadratic saving after combining the slots.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal NNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement ChargedBandLaw

noncomputable section

variable {m H p : ℕ} {c : ℚ} {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

theorem bad_measurable (c : ℚ) (box : Boxes m H) (r : ℕ) :
    MeasurableSet (bad c box r) :=
  (MeasurableSet.iUnion fun j => (gap_preserving j).measurable
    (gapAmbiguity_measurable _ _ _)).union
    (MeasurableSet.iUnion fun i => (local_preserving i).measurable
      (ambiguous_measurable _ _ _))

private theorem slots_bound {α : Type} [MeasurableSpace α] (μ : Measure α) {s : ℕ}
    (f : Fin s → α → ℝ) (hf : ∀ i, MeasurePreserving (f i) μ unitLaw)
    (E : Fin s → Set ℝ) (he : ∀ i, MeasurableSet (E i)) {a : ℝ}
    (hb : ∀ i, unitLaw (E i) ≤ ENNReal.ofReal a) :
    μ (⋃ i, {z | f i z ∈ E i}) ≤ ENNReal.ofReal (s * a) := by
  apply (measure_iUnion_le _).trans
  rw [tsum_fintype, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_natCast]
  calc
    _ ≤ ∑ _ : Fin s, ENNReal.ofReal a := by
      refine Finset.sum_le_sum fun i _ => ?_
      exact ((hf i).measure_preimage (he i).nullMeasurableSet).trans_le (hb i)
    _ = _ := by simp

private theorem address_cube (m : ℕ) : ((m:ℝ) + 1)^3 ≤ 2^(3 * addressBits m) := by
  have h : (m:ℝ) + 1 ≤ 2^addressBits m := by exact_mod_cast lt_addressWidth m
  rw [Nat.mul_comm, pow_mul]
  exact pow_le_pow_left₀ (by positivity) h _

private def share (m r : ℕ) : ℝ := 1 / (((m:ℝ)+1)^3 * 2^r)

private theorem gap_tail (hc : 0 < c) (hc1 : c ≤ 1) (m r : ℕ) :
    source m (badGap c m r) ≤ ENNReal.ofReal (((m:ℝ)+1) * share m r) := by
  rw [← Nat.cast_add_one]
  refine slots_bound (source m) _ gap_preserving
    (fun _ => gapAmbiguity (1-c) m (3 * addressBits m + r))
    (fun _ => gapAmbiguity_measurable _ _ _) (fun _ => ?_)
  apply (gap_uniform_tail (survival_nonneg hc1) (survival_unit hc) m _).trans
  apply ENNReal.ofReal_le_ofReal
  unfold share
  rw [pow_add, ← mul_assoc]
  apply one_div_le_one_div_of_le (by positivity)
  exact mul_le_mul_of_nonneg_right
    ((address_cube m).trans (le_mul_of_one_le_left (by positivity) (by norm_num))) (by positivity)

private theorem local_tail (hv : Valid c p cut box) (r : ℕ) :
    source m (badLocal box r) ≤ ENNReal.ofReal ((m:ℝ) * (H * share m r)) := by
  refine slots_bound (source m) _ local_preserving (ambiguous box (precision m r))
    (ambiguous_measurable _ _) (fun i => ?_)
  apply (ambiguous_mass hv (precision m r) i).trans
  apply ENNReal.ofReal_le_ofReal
  have hs : 4 * ((m:ℝ)+1)^3 ≤ 2^(5 * addressBits m + 5) := by
    calc
      _ ≤ (2:ℝ)^2 * 2^(3*addressBits m) := by
        rw [show (2:ℝ)^2 = 4 by norm_num]
        exact mul_le_mul_of_nonneg_left (address_cube m) (by norm_num)
      _ ≤ _ := by rw [← pow_add]; exact pow_le_pow_right₀ (by norm_num) (by omega)
  unfold precision share
  rw [pow_add, mul_comm (4:ℝ), mul_div_assoc]
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  rw [div_le_div_iff₀ (by positivity) (by positivity), one_mul, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right hs (by positivity)

/-- The probability of needing more precision is bounded by this
coefficient times the geometric tail. -/
def tailFactor (m H : ℕ) : ℝ := (H+1:ℝ) / ((m:ℝ)+1)^2

theorem tailFactor_nonneg (m H : ℕ) : 0 ≤ tailFactor m H := by unfold tailFactor; positivity

theorem bad_mass (hv : Valid c p cut box) (r : ℕ) :
    source m (bad c box r) ≤ ENNReal.ofReal (tailFactor m H * (1/2:ℝ)^r) := by
  refine (measure_union_le _ _).trans ((add_le_add (gap_tail hv.positive hv.unit m r)
    (local_tail hv r)).trans ?_)
  have hp : 0 ≤ share m r := by unfold share; positivity
  rw [← ENNReal.ofReal_add (by positivity) (by positivity)]
  apply ENNReal.ofReal_le_ofReal
  calc
    _ ≤ (H+1:ℝ) * ((m:ℝ)+1) * share m r := by
      nlinarith only [mul_nonneg (Nat.cast_nonneg (α:=ℝ) H) hp]
    _ = _ := by unfold tailFactor share; rw [div_pow, one_pow]; field_simp

theorem ae_clear (hv : Valid c p cut box) :
    ∀ᵐ z ∂source m, ∃ r, z ∉ bad c box r := by
  apply ae_resolves _ _ ⟨_, tailFactor_nonneg m H⟩
  intro r
  apply (bad_mass hv r).trans_eq
  rw [ENNReal.ofReal_mul (tailFactor_nonneg m H), ENNReal.ofReal_pow (by norm_num),
    one_div, ENNReal.ofReal_inv_of_pos (by norm_num),
    ENNReal.ofReal_eq_coe_nnreal (tailFactor_nonneg m H)]
  norm_num
  rfl

end

end KVReads.Li.Marks
