module

public import KVReads.RefineKV.PageBounds
public import KVReads.RefineKV.Redistribution
import Mathlib.Tactic

/-! RefineKV's normalized Eq. 4 for any mixture of open and centroid pages. -/

@[expose] public section

namespace KVReads.RefineKV

open scoped BigOperators

variable {ι V : Type*} [Fintype ι] [DecidableEq ι] [NormedAddCommGroup V]

noncomputable def mixedMass (pages : ι → Page V) (opened : Finset ι) (suffixMass : ℝ) : ℝ :=
  suffixMass + ∑ c ∈ opened, (pages c).exactMass +
    ∑ c ∈ Finset.univ \ opened, (pages c).centroidMass

noncomputable def remainingMargin (pages : ι → Page V) (opened : Finset ι) : ℝ :=
  ∑ c ∈ Finset.univ \ opened, (pages c).massMargin

noncomputable def remainingDistortion (pages : ι → Page V) (opened : Finset ι) (Vmax : ℝ) : ℝ :=
  ∑ c ∈ Finset.univ \ opened, (pages c).distortion Vmax

private noncomputable def remainingGain (pages : ι → Page V) (opened : Finset ι) : ℝ :=
  ∑ c ∈ Finset.univ \ opened, ((pages c).exactMass - (pages c).centroidMass)

private theorem sum_split {A : Type*} [AddCommMonoid A] (opened : Finset ι) (f : ι → A) :
    (∑ c, f c) = (∑ c ∈ opened, f c) + ∑ c ∈ Finset.univ \ opened, f c := by
  rw [add_comm]
  exact (Finset.sum_sdiff (Finset.subset_univ opened)).symm

/-- Express mixed mass in the initial-mass-plus-open-gains coordinates used by the cache. -/
theorem mixedMass_eq_initial_add_gains (pages : ι → Page V) (opened : Finset ι) (suffixMass : ℝ) :
    mixedMass pages opened suffixMass = (suffixMass + ∑ c, (pages c).centroidMass) +
      ∑ c ∈ opened, ((pages c).exactMass - (pages c).centroidMass) := by
  rw [mixedMass, sum_split opened, Finset.sum_sub_distrib]
  abel

theorem mixedMass_pos_of_suffix_pos (pages : ι → Page V) (opened : Finset ι)
    {suffixMass : ℝ} (h : 0 < suffixMass) : 0 < mixedMass pages opened suffixMass :=
  add_pos_of_pos_of_nonneg
    (add_pos_of_pos_of_nonneg h (Finset.sum_nonneg fun c _ ↦ (pages c).exactMass_pos.le))
    (Finset.sum_nonneg fun c _ ↦ (pages c).centroidMass_pos.le)

variable [NormedSpace ℝ V]

noncomputable def exactPrefixNumerator (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) : V :=
  suffixMass • suffixValue + ∑ c ∈ opened, (pages c).exactMass • (pages c).exactValue

noncomputable def mixedNumerator (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) : V :=
  exactPrefixNumerator pages opened suffixMass suffixValue +
    ∑ c ∈ Finset.univ \ opened, (pages c).centroidMass • (pages c).meanValue

/-- Intermediate numerator with mixed masses and exact within-page conditional values. -/
private noncomputable def hybridNumerator (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) : V :=
  exactPrefixNumerator pages opened suffixMass suffixValue +
    ∑ c ∈ Finset.univ \ opened, (pages c).centroidMass • (pages c).exactValue

private noncomputable def correctionNumerator (pages : ι → Page V) (opened : Finset ι) : V :=
  ∑ c ∈ Finset.univ \ opened,
    ((pages c).exactMass - (pages c).centroidMass) • (pages c).exactValue

/-- Dense attention. The exact suffix is supplied by its mass and conditional value. -/
noncomputable def denseOutput (pages : ι → Page V) (suffixMass : ℝ) (suffixValue : V) : V :=
  (suffixMass + ∑ c, (pages c).exactMass)⁻¹ •
    (suffixMass • suffixValue + ∑ c, (pages c).exactMass • (pages c).exactValue)

omit [DecidableEq ι] in
/-- Original row-level softmax, with the suffix numerator kept exact. -/
theorem denseOutput_eq_rows (pages : ι → Page V) (suffixMass : ℝ) (suffixValue : V) :
    denseOutput pages suffixMass suffixValue =
      (suffixMass + ∑ c, ∑ i, Real.exp ((pages c).score i))⁻¹ •
      (suffixMass • suffixValue + ∑ c, ∑ i, Real.exp ((pages c).score i) • (pages c).value i) := by
  simp only [denseOutput, Page.exactMass_smul_exactValue]
  rfl

/-- Exact attention on the suffix and open rows, using the unweighted mean on each closed page. -/
noncomputable def mixedOutput (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) : V :=
  (mixedMass pages opened suffixMass)⁻¹ • mixedNumerator pages opened suffixMass suffixValue

private theorem denseOutput_eq_corrected (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) :
    denseOutput pages suffixMass suffixValue =
      (mixedMass pages opened suffixMass + remainingGain pages opened)⁻¹ •
        (hybridNumerator pages opened suffixMass suffixValue + correctionNumerator pages opened) := by
  have hmass : suffixMass + ∑ c, (pages c).exactMass =
      mixedMass pages opened suffixMass + remainingGain pages opened := by
    unfold mixedMass remainingGain
    rw [sum_split opened, Finset.sum_sub_distrib]
    abel
  have hnum : suffixMass • suffixValue + ∑ c, (pages c).exactMass • (pages c).exactValue =
      hybridNumerator pages opened suffixMass suffixValue + correctionNumerator pages opened := by
    unfold hybridNumerator exactPrefixNumerator correctionNumerator
    rw [sum_split opened]
    simp only [sub_smul, Finset.sum_sub_distrib]
    abel
  rw [denseOutput, hmass, hnum]

private theorem norm_hybrid_le (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) (Vmax : ℝ) (hs : 0 ≤ suffixMass)
    (hsval : ‖suffixValue‖ ≤ Vmax) (hcap : ∀ c, (pages c).cap ≤ Vmax) :
    ‖hybridNumerator pages opened suffixMass suffixValue‖ ≤ mixedMass pages opened suffixMass * Vmax := by
  let u := fun c ↦ (pages c).exactValue
  let z := fun c ↦ (pages c).exactMass
  let a := fun c ↦ (pages c).centroidMass
  let closed := Finset.univ \ opened
  have hu (c : ι) : ‖u c‖ ≤ Vmax := (pages c).norm_exactValue_le.trans (hcap c)
  have hsuf : ‖suffixMass • suffixValue‖ ≤ suffixMass * Vmax := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hs]
    exact mul_le_mul_of_nonneg_left hsval hs
  have hop := norm_weighted_sum_le_const opened z u Vmax
    (fun c _ ↦ (pages c).exactMass_pos.le) (fun c _ ↦ hu c)
  have hcl := norm_weighted_sum_le_const closed a u Vmax
    (fun c _ ↦ (pages c).centroidMass_pos.le) (fun c _ ↦ hu c)
  calc
    ‖hybridNumerator pages opened suffixMass suffixValue‖ ≤
        ‖suffixMass • suffixValue + ∑ c ∈ opened, z c • u c‖ +
          ‖∑ c ∈ closed, a c • u c‖ := norm_add_le _ _
    _ ≤ (‖suffixMass • suffixValue‖ + ‖∑ c ∈ opened, z c • u c‖) +
          ‖∑ c ∈ closed, a c • u c‖ := by gcongr; apply norm_add_le
    _ ≤ (suffixMass * Vmax + (∑ c ∈ opened, z c) * Vmax) + (∑ c ∈ closed, a c) * Vmax :=
      add_le_add (add_le_add hsuf hop) hcl
    _ = _ := by dsimp [mixedMass, closed, a, z]; ring

private theorem norm_hybrid_sub_mixed_le (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) (Vmax : ℝ) (hV : 0 < Vmax) :
    ‖hybridNumerator pages opened suffixMass suffixValue - mixedNumerator pages opened suffixMass suffixValue‖ ≤
      2 * Vmax * remainingDistortion pages opened Vmax := by
  let closed := Finset.univ \ opened
  let a := fun c ↦ (pages c).centroidMass
  let err := fun c ↦ (pages c).exactValue - (pages c).meanValue
  let cap := fun c ↦ 2 * (pages c).cap * Real.tanh ((pages c).delta / 2)
  calc
    ‖hybridNumerator pages opened suffixMass suffixValue - mixedNumerator pages opened suffixMass suffixValue‖ =
        ‖∑ c ∈ closed, a c • err c‖ := by
          simp [hybridNumerator, mixedNumerator, closed, a, err, smul_sub, Finset.sum_sub_distrib]
    _ ≤ ∑ c ∈ closed, a c * cap c := norm_weighted_sum_le closed a cap err
      (fun c _ ↦ (pages c).centroidMass_pos.le) (fun c _ ↦ (pages c).norm_exactValue_sub_meanValue)
    _ = _ := by
      rw [remainingDistortion, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro c _
      dsimp [a, cap, Page.distortion]
      field_simp

/-- For any shared choice of open pages, the mixed output obeys the per-head RefineKV
Eq. 4 bound. The positive mixed mass allows an empty suffix or an empty prompt. -/
theorem mixed_error_le (pages : ι → Page V) (opened : Finset ι)
    (suffixMass : ℝ) (suffixValue : V) (Vmax : ℝ) (hV : 0 < Vmax)
    (hs : 0 ≤ suffixMass) (hsval : ‖suffixValue‖ ≤ Vmax) (hcap : ∀ c, (pages c).cap ≤ Vmax)
    (hZ : 0 < mixedMass pages opened suffixMass) :
    ‖denseOutput pages suffixMass suffixValue - mixedOutput pages opened suffixMass suffixValue‖ ≤
      Vmax * (2 * (remainingMargin pages opened / (mixedMass pages opened suffixMass + remainingMargin pages opened) +
        remainingDistortion pages opened Vmax / mixedMass pages opened suffixMass)) := by
  let Z := mixedMass pages opened suffixMass
  let M := remainingMargin pages opened
  let D := remainingDistortion pages opened Vmax
  let G := remainingGain pages opened
  let H := hybridNumerator pages opened suffixMass suffixValue
  let N := mixedNumerator pages opened suffixMass suffixValue
  let K := correctionNumerator pages opened
  have hG : 0 ≤ G := Finset.sum_nonneg fun c _ ↦ (pages c).gain_bounds.1
  have hGM : G ≤ M := Finset.sum_le_sum fun c _ ↦ (pages c).gain_bounds.2
  have hZG : 0 < Z + G := add_pos_of_pos_of_nonneg hZ hG
  have hZM : 0 < Z + M := add_pos_of_pos_of_nonneg hZ (hG.trans hGM)
  have hfrac : G / (Z + G) ≤ M / (Z + M) := by
    apply (div_le_div_iff₀ hZG hZM).2
    nlinarith only [mul_le_mul_of_nonneg_right hGM hZ.le]
  have hK : ‖K‖ ≤ G * Vmax := norm_weighted_sum_le_const (Finset.univ \ opened)
    (fun c ↦ (pages c).exactMass - (pages c).centroidMass) (fun c ↦ (pages c).exactValue) Vmax
    (fun c _ ↦ (pages c).gain_bounds.1) (fun c _ ↦ (pages c).norm_exactValue_le.trans (hcap c))
  have hmass : ‖denseOutput pages suffixMass suffixValue - Z⁻¹ • H‖ ≤
      2 * Vmax * (M / (Z + M)) := by
    rw [denseOutput_eq_corrected pages opened]
    exact (norm_redistribution_le hZ hG H K
      (norm_hybrid_le pages opened suffixMass suffixValue Vmax hs hsval hcap) hK).trans
        (mul_le_mul_of_nonneg_left hfrac (by positivity))
  have hvalue : ‖Z⁻¹ • H - Z⁻¹ • N‖ ≤ 2 * Vmax * (D / Z) := calc
    ‖Z⁻¹ • H - Z⁻¹ • N‖ = ‖H - N‖ / Z := by
      rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hZ), div_eq_inv_mul]
    _ ≤ (2 * Vmax * D) / Z := div_le_div_of_nonneg_right
      (norm_hybrid_sub_mixed_le pages opened suffixMass suffixValue Vmax hV) hZ.le
    _ = _ := by ring
  calc
    ‖denseOutput pages suffixMass suffixValue - mixedOutput pages opened suffixMass suffixValue‖ ≤
        ‖denseOutput pages suffixMass suffixValue - Z⁻¹ • H‖ + ‖Z⁻¹ • H - Z⁻¹ • N‖ := by
          simpa only [dist_eq_norm, mixedOutput, Z, N] using
            dist_triangle (denseOutput pages suffixMass suffixValue) (Z⁻¹ • H) (Z⁻¹ • N)
    _ ≤ 2 * Vmax * (M / (Z + M)) + 2 * Vmax * (D / Z) := add_le_add hmass hvalue
    _ = Vmax * (2 * (M / (Z + M) + D / Z)) := by ring

/-- Specialization to a nonempty suffix given by its actual row logits and values. Its
conditional output and its positive mass are computed from the rows just as in dense attention. -/
theorem mixed_error_le_exact_suffix (pages : ι → Page V) (opened : Finset ι)
    (suffix : Page V) (Vmax : ℝ) (hV : 0 < Vmax) (hs : suffix.cap ≤ Vmax)
    (hcap : ∀ c, (pages c).cap ≤ Vmax) :
    ‖denseOutput pages suffix.exactMass suffix.exactValue -
      mixedOutput pages opened suffix.exactMass suffix.exactValue‖ ≤
      Vmax * (2 * (remainingMargin pages opened /
        (mixedMass pages opened suffix.exactMass + remainingMargin pages opened) +
        remainingDistortion pages opened Vmax / mixedMass pages opened suffix.exactMass)) :=
  mixed_error_le pages opened suffix.exactMass suffix.exactValue Vmax hV suffix.exactMass_pos.le
    (suffix.norm_exactValue_le.trans hs) hcap (mixedMass_pos_of_suffix_pos pages opened suffix.exactMass_pos)

end KVReads.RefineKV
