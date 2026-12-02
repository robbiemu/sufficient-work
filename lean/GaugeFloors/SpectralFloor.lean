module

public import GaugeFloors.DeterminantFloor
public import GaugeFloors.LeadingSingularValue
public import Mathlib.Analysis.InnerProductSpace.NormDet
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Express the determinant upper floor using the leading singular value and the spectral tail. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors

open FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

noncomputable def matrixSingularValue (T : Matrix n n ℝ) (i : ℕ) : ℝ :=
  (Matrix.toEuclideanLin T).singularValues i

omit [Nonempty n] in
theorem matrixSingularValue_nonneg (T : Matrix n n ℝ) (i : ℕ) :
    0 ≤ matrixSingularValue T i := (Matrix.toEuclideanLin T).singularValues_nonneg i

theorem matrixLeadingSingularValue_eq_operatorNorm (T : Matrix n n ℝ) :
    matrixSingularValue T 0 = ‖(Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T‖ := by
  have hd : 0 < Module.finrank ℝ (EuclideanSpace ℝ n) := by
    rw [finrank_euclideanSpace]
    exact Fintype.card_pos
  exact (operatorNorm_eq_leadingSingularValue ((Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T) hd).symm

theorem abs_det_eq_leading_mul_tail (T : Matrix n n ℝ) :
    |T.det| = matrixSingularValue T 0 * ∏ i ∈ Finset.range (Fintype.card n - 1),
      matrixSingularValue T (i + 1) := by
  let L := Matrix.toEuclideanLin T
  have hdet : L.det = T.det := by
    unfold L
    rw [Matrix.toEuclideanLin_eq_toLin_orthonormal, LinearMap.det_toLin]
  have h := L.normDet_eq_prod_singularValues
  rw [L.normDet_eq_abs_det, hdet, finrank_euclideanSpace] at h
  have hcard : Fintype.card n = (Fintype.card n - 1) + 1 := by
    have hpos : 0 < Fintype.card n := Fintype.card_pos
    omega
  rw [h]
  change (∏ i ∈ Finset.range (Fintype.card n), matrixSingularValue T i) = _
  conv_lhs => rw [hcard, Finset.prod_range_succ', mul_comm]

noncomputable def tailGeometricMean (T : Matrix n n ℝ) : ℝ :=
  (∏ i ∈ Finset.range (Fintype.card n - 1), matrixSingularValue T (i + 1)) ^
    ((Fintype.card n - 1 : ℕ) : ℝ)⁻¹

omit [Nonempty n] in
theorem tailGeometricMean_pow (T : Matrix n n ℝ) (hsize : 2 ≤ Fintype.card n) :
    tailGeometricMean T ^ (Fintype.card n - 1) =
      ∏ i ∈ Finset.range (Fintype.card n - 1), matrixSingularValue T (i + 1) := by
  let p := Fintype.card n - 1
  have hp : (p : ℝ) ≠ 0 := by exact_mod_cast (show p ≠ 0 by dsimp [p]; omega)
  let v := ∏ i ∈ Finset.range p, matrixSingularValue T (i + 1)
  have hv : 0 ≤ v := Finset.prod_nonneg fun i _ ↦ matrixSingularValue_nonneg _ _
  change (v ^ (p : ℝ)⁻¹) ^ p = v
  rw [← Real.rpow_natCast, ← Real.rpow_mul hv, inv_mul_cancel₀ hp, Real.rpow_one]

/-- Upper bound on the channel floor for every positive representative of the given spectrum. -/
theorem determinantSpectrumFloorUpper (X Y : Matrix n n ℝ)
    (hsize : 2 ≤ Fintype.card n) (hX : Above X 0) (hY : Above Y 0)
    {t : ℝ} (ht : 0 ≤ t) (hfloor : ∀ i j l, t ≤ X i j * Y j l) :
    let T := X * Y
    let k : ℝ := Fintype.card n
    t ≤ ((√(matrixSingularValue T 0) - √(tailGeometricMean T)) / k) ^ 2 := by
  let T := X * Y
  let k : ℝ := Fintype.card n
  let m := matrixSingularValue T 0
  let g := tailGeometricMean T
  let p := Fintype.card n - 1
  change t ≤ ((√m - √g) / k) ^ 2
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hg : 0 ≤ g := Real.rpow_nonneg (Finset.prod_nonneg fun i _ ↦ matrixSingularValue_nonneg _ _) _
  have hm_eq : m = ‖(Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T‖ :=
    matrixLeadingSingularValue_eq_operatorNorm T
  have hspos : 0 < averageRowSum T := by
    have hentry (i j : n) : 0 < T i j := by
      change 0 < (X * Y) i j
      rw [Matrix.mul_apply]
      exact Finset.sum_pos (fun l _ ↦ mul_pos (hX i l) (hY l j)) Finset.univ_nonempty
    exact div_pos (Finset.sum_pos
      (fun i _ ↦ Finset.sum_pos (fun j _ ↦ hentry i j) Finset.univ_nonempty) Finset.univ_nonempty) hk
  have hsm : averageRowSum T ≤ m := hm_eq ▸ averageRowSum_le_operatorNorm T
  have hm : 0 < m := hspos.trans_le hsm
  have hcap : k * √t ≤ √m :=
    (positiveFactors_det_bound X Y hX hY ht hfloor).1.trans (Real.sqrt_le_sqrt hsm)
  have hdet' : |T.det| ≤ m * (√m - k * √t) ^ (2 * p) := by
    obtain ⟨ha, hb⟩ := determinantChannelFloor X Y hX hY ht hfloor
    simpa only [hm_eq] using ha.trans hb
  rw [abs_det_eq_leading_mul_tail, ← tailGeometricMean_pow T hsize] at hdet'
  have hdet : g ^ p ≤ (√m - k * √t) ^ (2 * p) := le_of_mul_le_mul_left hdet' hm
  have hr : √g ≤ √m - k * √t := by
    by_contra! hlt
    have hp : 2 * p ≠ 0 := by dsimp [p]; omega
    have hstrict := pow_lt_pow_left₀ hlt (sub_nonneg.mpr hcap) hp
    have hpow : (√g) ^ (2 * p) = g ^ p := by rw [pow_mul, Real.sq_sqrt hg]
    rw [hpow] at hstrict
    exact (not_lt_of_ge hdet) hstrict
  have hle : √t ≤ (√m - √g) / k := by
    apply (le_div_iff₀ hk).mpr
    linarith [mul_comm k (√t)]
  simpa only [Real.sq_sqrt ht] using pow_le_pow_left₀ (Real.sqrt_nonneg _) hle 2

end GaugeFloors
