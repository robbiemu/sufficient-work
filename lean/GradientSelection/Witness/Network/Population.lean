module

public import GradientSelection.Witness.Network.PopulationMoments
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! The two indistinguishable panels have opposite centered population
alignment for every positive minibatch size up to the selected set size. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped BigOperators InnerProductSpace
open Real

variable {k b : ℕ}

private theorem finiteAverage_coordinate {I C : Type*} [Fintype I] [Fintype C]
    (f : I → EuclideanSpace ℝ C) (j : C) :
    finiteAverage f j = finiteAverage (fun i ↦ f i j) := by
  rw [finiteAverage_eq_inv_smul_sum, finiteAverage_eq_inv_smul_sum, PiLp.smul_apply]
  change (Fintype.card I : ℝ)⁻¹ •
    (PiLp.projₗ (𝕜 := ℝ) 2 (fun _ : C ↦ ℝ) j) (∑ i, f i) = _
  rw [map_sum]
  rfl

/-- The four head coordinates alone give the manuscript's lower bound on the
squared norm of the half-difference between the group means. -/
theorem meanDifference_norm_sq_lower (hk : 0 < k) (s : Bool) :
    1745/46818 ≤ ‖meanDifference k s‖^2 := by
  let _ : Nonempty (Fin k) := ⟨⟨0,hk⟩⟩
  let coord : Fin 4 ↪ (Fin 6 ⊕ (Option (Panel k) ⊕ Option (Panel k))) :=
    ⟨fun j ↦ .inl (Fin.castLE (by decide) j), fun i j h ↦
      Fin.ext (congrArg (fun x : Fin 6 ↦ x.val) (Sum.inl.inj h))⟩
  have hmean (group : Bool) (j : Fin 4) :
      groupMean k s group (coord j) =
        (if group then ![-(4/9 : ℝ), 4/9, -1/9, 1/9]
          else ![-(3/17 : ℝ), 3/17, -1/17, 1/17]) j := by
    rw [groupMean, finiteAverage_coordinate]
    have hrow (i : Fin k) : candidateGradient s group i (coord j) =
        (if group then ![-(4/9 : ℝ), 4/9, -1/9, 1/9]
          else ![-(3/17 : ℝ), 3/17, -1/17, 1/17]) j := by
      change candidateGradient s group i (.inl (Fin.castLE (by decide) j)) = _
      cases group <;> fin_cases j <;>
        norm_num [candidateGradient, parameterVector, gradient, parameterRow, Fin.castLE,
          featureValue, wrongProbability]
    simp_rw [hrow]
    exact finiteAverage_const _
  have hh : ∑ j : Fin 4, (meanDifference k s (coord j))^2 = (1745/46818 : ℝ) := by
    simp only [meanDifference, PiLp.smul_apply, PiLp.sub_apply, hmean, ite_true,
      smul_eq_mul]
    norm_num [Fin.sum_univ_succ]
  rw [EuclideanSpace.real_norm_sq_eq]
  calc
    _ = ∑ j ∈ Finset.univ.map coord, (meanDifference k s j)^2 := by
      simpa only [Finset.sum_map] using hh.symm
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      (fun _ _ _ ↦ sq_nonneg _)

private theorem batchVariance_bounds (hb : 0 < b) (hbk : b ≤ k) (group : Bool) :
    let v := groupVariance group * ((b : ℝ)⁻¹ - (k : ℝ)⁻¹)
    0 ≤ v ∧ v ≤ 1/4608 := by
  have hb' : 0 < (b : ℝ) := by exact_mod_cast hb
  have hk' : 0 < (k : ℝ) := by exact_mod_cast hb.trans_le hbk
  have hb1 : (1 : ℝ) ≤ b := by exact_mod_cast hb
  have hbk' : (b : ℝ) ≤ k := by exact_mod_cast hbk
  have hsub : 0 ≤ (b : ℝ)⁻¹ - (k : ℝ)⁻¹ :=
    sub_nonneg.mpr ((inv_le_inv₀ hk' hb').mpr hbk')
  have hsub' : (b : ℝ)⁻¹ - (k : ℝ)⁻¹ ≤ 1 := by
    have hi := (inv_le_inv₀ hb' (show (0 : ℝ) < 1 by norm_num)).mpr hb1
    calc
      _ ≤ (b : ℝ)⁻¹ := sub_le_self _ (inv_nonneg.mpr hk'.le)
      _ ≤ 1 := by simpa using hi
  obtain ⟨hv, hv'⟩ := groupVariance_bounds group
  exact ⟨mul_nonneg hv hsub, (mul_le_of_le_one_right hv hsub').trans hv'⟩

/-- Expected batch inner product divided by the square root of the product
of expected squared norms. Nested finite averages sample the two batches
independently, each uniformly without replacement. -/
def centeredPopulationAlignment (k b : ℕ) (s : Bool) : ℝ :=
  let H := centeredBatch (k := k) (b := b) s true
  let E := centeredBatch (k := k) (b := b) s s
  finiteAverage (fun A ↦ finiteAverage (fun B ↦ ⟪H A, E B⟫_ℝ)) /
    √(finiteAverage (fun A ↦ ‖H A‖^2) * finiteAverage (fun B ↦ ‖E B‖^2))

theorem centered_population_formula (hb : 0 < b) (hbk : b ≤ k) (s : Bool) :
    let d := ‖meanDifference k s‖^2
    let f := (b : ℝ)⁻¹ - (k : ℝ)⁻¹
    centeredPopulationAlignment k b s = groupSign s * d /
      √((d + groupVariance true * f) * (d + groupVariance s * f)) := by
  let _ := batch_nonempty hbk
  dsimp only [centeredPopulationAlignment]
  simp_rw [centeredBatch_norm_sq hb hbk, finiteAverage_const, finiteAverage_inner_right,
    finiteAverage_inner_left, finiteAverage_centeredBatch hb hbk]
  simp only [show groupSign true = 1 from rfl, one_smul, real_inner_smul_right,
    real_inner_self_eq_norm_sq]

theorem centered_population_separation (hb : 0 < b) (hbk : b ≤ k) :
    99/100 < centeredPopulationAlignment k b true ∧
      centeredPopulationAlignment k b false < -(99/100) := by
  have hmag (s : Bool) :
      99/100 < ‖meanDifference k s‖^2 /
        √((‖meanDifference k s‖^2 + groupVariance true * ((b : ℝ)⁻¹ - (k : ℝ)⁻¹)) *
          (‖meanDifference k s‖^2 + groupVariance s * ((b : ℝ)⁻¹ - (k : ℝ)⁻¹))) := by
    obtain ⟨h₁, h₂⟩ := batchVariance_bounds hb hbk true
    obtain ⟨h₃, h₄⟩ := batchVariance_bounds hb hbk s
    exact populationMagnitude_gt (meanDifference_norm_sq_lower (hb.trans_le hbk) s) h₁ h₃ h₂ h₄
  constructor
  · rw [centered_population_formula hb hbk]
    simpa [groupSign] using hmag true
  · rw [centered_population_formula hb hbk]
    simpa [groupSign, neg_div] using neg_lt_neg (hmag false)

end GradientSelection.Witness.Network
