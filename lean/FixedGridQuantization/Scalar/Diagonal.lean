module

public import FixedGridQuantization.Scalar.Basic
public import FixedGridQuantization.Scalar.DiagonalChannel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Positive diagonal gauges have independent choices of signed unit contributions. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

variable {k : ℕ}

abbrev PositiveScales (k : ℕ) := {t : Vec k // ∀ i, 0 < t i}

noncomputable def diagonalGauge (t : PositiveScales k) : Gauge k where
  val := Matrix.diagonal t.val
  inv := Matrix.diagonal (fun i => (t.val i)⁻¹)
  val_inv := by simp [diagonal_mul_diagonal, fun i => (t.property i).ne']
  inv_val := by simp [diagonal_mul_diagonal, fun i => (t.property i).ne']

/-- Decode the original row and column after a positive diagonal matrix and its inverse. -/
noncomputable def diagonalDecoded (a b : Vec k) (t : PositiveScales k) : ℝ :=
  dotProduct (ternary ∘ (a ᵥ* (diagonalGauge t).val))
    (ternary ∘ ((diagonalGauge t)⁻¹.val *ᵥ b))

theorem diagonalDecoded_eq_sum (a b : Vec k) (t : PositiveScales k) :
    diagonalDecoded a b t = ∑ i, diagonalChannel (a i) (b i) (t.val i) := by
  unfold diagonalDecoded dotProduct
  apply Finset.sum_congr rfl
  intro i _
  change ternary ((a ᵥ* Matrix.diagonal t.val) i) *
    ternary ((Matrix.diagonal (fun j => (t.val j)⁻¹) *ᵥ b) i) = _
  rw [vecMul_diagonal, mulVec_diagonal]
  simp only [diagonalChannel, div_eq_mul_inv, mul_comm (a i) (t.val i), mul_comm (b i)]

noncomputable def positiveIndices (a b : Vec k) : Finset (Fin k) :=
  Finset.univ.filter (fun i => 1 / 4 < a i * b i)

noncomputable def negativeIndices (a b : Vec k) : Finset (Fin k) :=
  Finset.univ.filter (fun i => a i * b i < -(1 / 4))

def intInterval (lo hi : ℤ) : Set ℝ := (Int.cast : ℤ → ℝ) '' Set.Icc lo hi

private theorem select_channels (a b : Vec k) (U : Finset (Fin k)) (s : ℝ)
    (hU : ∀ i ∈ U, ∃ t : ℝ, 0 < t ∧ diagonalChannel (a i) (b i) t = s) :
    ∃ t : PositiveScales k, diagonalDecoded a b t = U.card * s := by
  classical
  have h (i : Fin k) :
      ∃ t : ℝ, 0 < t ∧ diagonalChannel (a i) (b i) t = if i ∈ U then s else 0 := by
    by_cases hi : i ∈ U
    · simpa only [ite_eq_left hi] using hU i hi
    · simpa only [ite_eq_right hi] using diagonalChannel_zero (a i) (b i)
  choose t ht hval using h
  refine ⟨⟨t, ht⟩, ?_⟩
  rw [diagonalDecoded_eq_sum]
  simp only [hval]
  simp

private theorem diagonal_output_bounds (a b : Vec k) (t : PositiveScales k) :
    diagonalDecoded a b t ∈ intInterval (-((negativeIndices a b).card : ℤ))
      ((positiveIndices a b).card : ℤ) := by
  classical
  let f i := diagonalChannel (a i) (b i) (t.val i)
  let P := Finset.univ.filter (fun i => f i = 1)
  let N := Finset.univ.filter (fun i => f i = -1)
  have cases' i := diagonalChannel_cases (a i) (b i) (t.property i)
  have hPos : P ⊆ positiveIndices a b := by
    intro i hi
    have h : f i = 1 := (Finset.mem_filter.mp hi).2
    rcases cases' i with hz | hp | hn
    · change f i = 0 at hz; linarith
    · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hp.2⟩
    · have he : f i = -1 := hn.1; linarith
  have hNeg : N ⊆ negativeIndices a b := by
    intro i hi
    have h : f i = -1 := (Finset.mem_filter.mp hi).2
    rcases cases' i with hz | hp | hn
    · change f i = 0 at hz; linarith
    · have he : f i = 1 := hp.1; linarith
    · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hn.2⟩
  have hval (i) : f i = (if f i = 1 then 1 else 0 : ℝ) - (if f i = -1 then 1 else 0) := by
    rcases cases' i with hz | hp | hn
    · change f i = 0 at hz; norm_num [hz]
    · have he : f i = 1 := hp.1; norm_num [he]
    · have he : f i = -1 := hn.1; norm_num [he]
  refine ⟨(P.card : ℤ) - N.card, ?_, ?_⟩
  · have hP := Finset.card_le_card hPos
    have hN := Finset.card_le_card hNeg
    change _ ≤ _ ∧ _ ≤ _
    omega
  · rw [diagonalDecoded_eq_sum]
    change _ = ∑ i, f i
    conv_rhs => arg 2; ext i; rw [hval i]
    simp [Finset.sum_sub_distrib, P, N]

/-- The manuscript's restricted-gauge proposition. Every integer in the interval
occurs and every positive diagonal gauge gives one of these integers. -/
theorem unit_ternary_diagonal (a b : Vec k) :
    Set.range (diagonalDecoded a b) =
      intInterval (-((negativeIndices a b).card : ℤ)) ((positiveIndices a b).card : ℤ) := by
  apply Set.Subset.antisymm
  · rintro _ ⟨t, rfl⟩
    exact diagonal_output_bounds a b t
  · rintro _ ⟨q, ⟨hlo, hhi⟩, rfl⟩
    by_cases hq : 0 ≤ q
    · obtain ⟨U, hU, hcard⟩ := Finset.exists_subset_card_eq (s := positiveIndices a b)
        (n := q.toNat) (by omega)
      obtain ⟨t, ht⟩ := select_channels a b U 1 (fun i hi =>
        diagonalChannel_one _ _ (Finset.mem_filter.mp (hU hi)).2)
      refine ⟨t, ?_⟩
      rw [ht, mul_one, hcard]
      exact_mod_cast Int.toNat_of_nonneg hq
    · obtain ⟨U, hU, hcard⟩ := Finset.exists_subset_card_eq (s := negativeIndices a b)
        (n := (-q).toNat) (by omega)
      obtain ⟨t, ht⟩ := select_channels a b U (-1) (fun i hi =>
        diagonalChannel_neg_one _ _ (Finset.mem_filter.mp (hU hi)).2)
      refine ⟨t, ?_⟩
      rw [ht, mul_neg_one, hcard]
      exact_mod_cast (show -(((-q).toNat : ℕ) : ℤ) = q by omega)

/-- The squared distance to the integer interval is attained by a positive
diagonal gauge for the supplied input, including at the threshold ties. -/
theorem unit_ternary_diagonal_minimum (a b : Vec k) :
    IsLeast (Set.range (fun t => |diagonalDecoded a b t - dotProduct a b| ^ 2))
      (Metric.infDist (dotProduct a b)
        (intInterval (-((negativeIndices a b).card : ℤ)) ((positiveIndices a b).card : ℤ)) ^ 2) := by
  let S := intInterval (-((negativeIndices a b).card : ℤ)) ((positiveIndices a b).card : ℤ)
  have hS : S.Finite := (Set.finite_Icc _ _).image _
  have hne : S.Nonempty := ⟨0, 0, ⟨by simp, by simp⟩, by simp⟩
  obtain ⟨z, hz, hdist⟩ := hS.isCompact.exists_infDist_eq_dist hne (dotProduct a b)
  obtain ⟨t, rfl⟩ := (unit_ternary_diagonal a b).ge hz
  refine ⟨⟨t, congrArg (· ^ 2) ?_⟩, ?_⟩
  · simpa only [Real.dist_eq, abs_sub_comm (dotProduct a b)] using hdist.symm
  · rintro _ ⟨t', rfl⟩
    apply pow_le_pow_left₀ Metric.infDist_nonneg
    have hmem := (unit_ternary_diagonal a b).le (Set.mem_range_self t')
    simpa only [Real.dist_eq, abs_sub_comm (dotProduct a b)] using
      (Metric.infDist_le_dist_of_mem (x := dotProduct a b) hmem)

end FixedGridQuantization.Scalar
