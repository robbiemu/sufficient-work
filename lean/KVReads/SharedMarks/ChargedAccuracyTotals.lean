module

public import KVReads.SharedMarks.ChargedAccuracyRows
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Exact reference and Horvitz–Thompson totals

The pool index excludes the retained row. Each estimator below uses the same
formulas as the true totals, with marked coefficients in place of pool weights.
-/

@[expose] public section

open MeasureTheory
open scoped InnerProductSpace

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

variable {ι E : Type*} [Fintype ι] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Number of visible rows, including the reference. -/
def rowCount (ι : Type*) [Fintype ι] : ℝ := Fintype.card ι + 1

/-- The reference always contributes exactly one. -/
def mass (w : ι → ℝ) : ℝ := 1 + ∑ i, w i

def numerator (w : ι → ℝ) (ref : E) (v : ι → E) : E := ref + ∑ i, w i • v i

def energy (w : ι → ℝ) (ref : E) (v : ι → E) : ℝ :=
  ‖ref‖ ^ 2 + ∑ i, w i * ‖v i‖ ^ 2

def mean (w : ι → ℝ) (ref : E) (v : ι → E) : E := (mass w)⁻¹ • numerator w ref v

def rms (w : ι → ℝ) (ref : E) (v : ι → E) : ℝ := Real.sqrt (energy w ref v / mass w)

/-- One mask per head and level, evaluated on the common real tape. -/
def htWeights (τ : ℝ) (w : ι → ℝ) (u : ι → ℝ) (i : ι) : ℝ := coeff τ (w i) (u i)

/-- The numerator error centered at the original dense output. -/
def residual (τ : ℝ) (w : ι → ℝ) (ref : E) (v : ι → E) (u : ι → ℝ) : E :=
  numerator (htWeights τ w u) ref v - mass (htWeights τ w u) • mean w ref v

theorem one_le_mass {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) : 1 ≤ mass w :=
  le_add_of_nonneg_right (Finset.sum_nonneg fun i _ => hw i)

theorem mass_pos {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) : 0 < mass w :=
  zero_lt_one.trans_le (one_le_mass hw)

omit [Fintype ι] in
theorem htWeights_nonneg {τ : ℝ} (hτ : 0 ≤ τ) (w u : ι → ℝ) (i : ι) :
    0 ≤ htWeights τ w u i := by
  unfold htWeights coeff
  split
  · exact hτ
  · exact le_rfl

theorem rowCount_pos : 0 < rowCount ι := by unfold rowCount; positivity

theorem mass_upper {w : ι → ℝ} {B : ℝ} (href : 1 ≤ B) (hw : ∀ i, w i ≤ B) :
    mass w ≤ B * rowCount ι := by
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun i _ => hw i)
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at hs
  unfold mass rowCount
  nlinarith

theorem mass_lower {w : ι → ℝ} {a : ℝ} (href : a ≤ 1) (hw : ∀ i, a ≤ w i) :
    a * rowCount ι ≤ mass w := by
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun i _ => hw i)
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at hs
  unfold mass rowCount
  nlinarith

theorem mass_smul_mean {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ref : E) (v : ι → E) :
    mass w • mean w ref v = numerator w ref v := by
  rw [mean, smul_smul, mul_inv_cancel₀ (mass_pos hw).ne', one_smul]

omit [InnerProductSpace ℝ E] in
theorem mass_mul_rms_sq {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ref : E) (v : ι → E) :
    mass w * rms w ref v ^ 2 = energy w ref v := by
  have hQ : 0 ≤ energy w ref v := add_nonneg (sq_nonneg _)
    (Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _))
  rw [rms, Real.sq_sqrt (div_nonneg hQ (mass_pos hw).le)]
  field_simp [(mass_pos hw).ne']

/-- Weighted squared distances from the dense mean lose exactly its squared norm times mass. -/
theorem centeredEnergy {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ref : E) (v : ι → E) :
    ‖ref - mean w ref v‖ ^ 2 + ∑ i, w i * ‖v i - mean w ref v‖ ^ 2 =
      energy w ref v - mass w * ‖mean w ref v‖ ^ 2 := by
  let o := mean w ref v
  have hinner : ⟪ref, o⟫_ℝ + ∑ i, w i * ⟪v i, o⟫_ℝ = mass w * ‖o‖ ^ 2 := by
    have h := congrArg (fun x => ⟪x, o⟫_ℝ) (mass_smul_mean hw ref v).symm
    simpa only [← show o = mean w ref v from rfl, numerator, inner_add_left, sum_inner,
      real_inner_smul_left, real_inner_self_eq_norm_sq] using h
  change ‖ref - o‖ ^ 2 + ∑ i, w i * ‖v i - o‖ ^ 2 = energy w ref v - mass w * ‖o‖ ^ 2
  have hrow (i : ι) : w i * ‖v i - o‖ ^ 2 =
      w i * ‖v i‖ ^ 2 - 2 * (w i * ⟪v i, o⟫_ℝ) + w i * ‖o‖ ^ 2 := by
    rw [norm_sub_sq_real]
    ring
  simp_rw [hrow]
  rw [norm_sub_sq_real, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.sum_mul]
  simp only [mass] at hinner ⊢
  unfold energy
  nlinarith

/-- Reference cancellation leaves only independent centered pool fluctuations. -/
theorem residual_eq_noiseSum {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (ref : E) (v : ι → E)
    (τ : ℝ) (u : ι → ℝ) :
    residual τ w ref v u = ∑ i, noise τ (w i) (u i) • (v i - mean w ref v) := by
  let o := mean w ref v
  let x := htWeights τ w u
  change numerator x ref v - mass x • o = ∑ i, (x i - w i) • (v i - o)
  calc
    _ = (numerator x ref v - mass x • o) - (numerator w ref v - mass w • o) := by
      rw [show mass w • o = numerator w ref v from mass_smul_mean hw ref v]
      abel
    _ = _ := by
      simp only [numerator, mass, add_smul, one_smul, Finset.sum_smul, smul_sub, sub_smul,
        Finset.sum_sub_distrib]
      abel

theorem massError_eq_noiseSum (τ : ℝ) (w u : ι → ℝ) :
    mass (htWeights τ w u) - mass w = ∑ i, noise τ (w i) (u i) := by
  simp [mass, htWeights, noise, Finset.sum_sub_distrib]

theorem residual_eq_mass_smul_error {τ : ℝ} (hτ : 0 ≤ τ) (w : ι → ℝ) (ref : E) (v : ι → E)
    (u : ι → ℝ) :
    residual τ w ref v u = mass (htWeights τ w u) •
      (mean (htWeights τ w u) ref v - mean w ref v) := by
  rw [smul_sub, mass_smul_mean (htWeights_nonneg hτ w u), residual]

omit [InnerProductSpace ℝ E] in
/-- The zero-RMS case vanishes on every tape, even on measure-zero threshold endpoints. -/
theorem values_zero_of_rms_zero {w : ι → ℝ} (hw : ∀ i, 0 < w i) (ref : E) (v : ι → E)
    (hM : rms w ref v = 0) : ref = 0 ∧ ∀ i, v i = 0 := by
  have hQ := mass_mul_rms_sq (fun i => (hw i).le) ref v
  rw [hM] at hQ
  have hrow (i : ι) : 0 ≤ w i * ‖v i‖ ^ 2 := mul_nonneg (hw i).le (sq_nonneg _)
  have hsum := Finset.sum_nonneg (s := Finset.univ) fun i _ => hrow i
  unfold energy at hQ
  constructor
  · apply norm_eq_zero.mp
    nlinarith [norm_nonneg ref]
  · intro i
    have hb := Finset.single_le_sum (s := Finset.univ) (fun j _ => hrow j) (Finset.mem_univ i)
    have hi : w i * ‖v i‖ ^ 2 = 0 := by nlinarith [hrow i, sq_nonneg ‖ref‖]
    exact norm_eq_zero.mp (pow_eq_zero_iff (by decide : 2 ≠ 0) |>.mp
      ((mul_eq_zero.mp hi).resolve_left (hw i).ne'))

end
end KVReads.SharedMarks.ChargedAccuracy
