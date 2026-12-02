module

public import GradientSelection.Centered.AnnularSums
public import GradientSelection.Centered.PlanarOptimum
public import GradientSelection.Conditioned.Objective

/-! Group the individual rows into the two exchanges and the signed common/outside
aggregate. The separate shell witnesses assemble into one admissible panel. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Matrix Module Set
open scoped InnerProductSpace BigOperators

variable {I E H : Type*} [Fintype I]
  [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

def members (label : I → Fin 3) (j : Fin 3) : Finset I := Finset.univ.filter (fun i ↦ label i = j)

def groups (label : I → Fin 3) (c : I → ℝ) (z : I → E) (j : Fin 3) : E :=
  ∑ i ∈ members label j, c i • z i

def groupLower (label : I → Fin 3) (c l R : I → ℝ) (j : Fin 3) : ℝ :=
  lowerRadius (members label j) (fun i ↦ |c i| *l i) (fun i ↦ |c i| *R i)

def groupUpper (label : I → Fin 3) (c R : I → ℝ) (j : Fin 3) : ℝ :=
  ∑ i ∈ members label j, |c i| * R i

private theorem rescale_row (e : E) (he : ‖e‖ = 1) {t l u : ℝ} (hl : 0 ≤ l) (hlu : l ≤ u)
    (v : E) (hv : ‖v‖ ∈ Icc (|t| *l) (|t| *u)) :
    ∃ w : E, ‖w‖ ∈ Icc l u ∧ t • w = v := by
  by_cases ht : t = 0
  · subst t
    have hv0 : v = 0 := norm_le_zero_iff.mp (by simpa using hv.2)
    refine ⟨l • e, ?_, by simp [hv0]⟩
    simpa [norm_smul, Real.norm_eq_abs, abs_of_nonneg hl, he] using hlu
  · refine ⟨t⁻¹ • v, ?_, by simp [smul_smul, ht]⟩
    have hn : ‖t⁻¹ • v‖ = ‖v‖ / |t| := by simp [norm_smul, div_eq_inv_mul]
    rw [hn]
    exact ⟨(le_div_iff₀ (abs_pos.mpr ht)).mpr (by simpa [mul_comm] using hv.1),
      (div_le_iff₀ (abs_pos.mpr ht)).mpr (by simpa [mul_comm] using hv.2)⟩

/-- The full three-vector attainable set is the product of the computed annuli, with
actual witnesses in the given space and with the signs of the row weights respected. -/
theorem group_realization_iff [FiniteDimensional ℝ E] (hd : 2 ≤ finrank ℝ E)
    (label : I → Fin 3) (c l R : I → ℝ) (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i)
    (v : Fin 3 → E) :
    (∃ z : I → E, (∀ i, ‖z i‖ ∈ Icc (l i) (R i)) ∧ groups label c z = v) ↔
      radial (groupLower label c l R) (groupUpper label c R) v := by
  classical
  let lows := fun i ↦ |c i| * l i
  let highs := fun i ↦ |c i| * R i
  have hlo i : 0 ≤ lows i := mul_nonneg (abs_nonneg _) (hl i)
  have hhi i : lows i ≤ highs i := mul_le_mul_of_nonneg_left (hu i) (abs_nonneg _)
  constructor
  · rintro ⟨z, hz, rfl⟩ j
    apply (sum_annuli_iff hd (members label j) lows highs hlo hhi _).mp
    refine ⟨fun i ↦ c i • z i, fun i _ ↦ ?_, rfl⟩
    rw [norm_smul, Real.norm_eq_abs]
    exact ⟨mul_le_mul_of_nonneg_left (hz i).1 (abs_nonneg _), mul_le_mul_of_nonneg_left (hz i).2 (abs_nonneg _)⟩
  · intro hv
    choose w hw hsum using fun j ↦ (sum_annuli_iff hd (members label j) lows highs hlo hhi (v j)).mpr (hv j)
    let e : Plane →ₗᵢ[ℝ] E := Conditioned.isometryOfFinrankLE (by simpa using hd)
    let one : Plane := EuclideanSpace.single 0 1
    have he : ‖e one‖ = 1 := by simp [one, EuclideanSpace.single]
    have hm (i : I) : i ∈ members label (label i) := by simp [members]
    choose z hz hzw using fun i ↦ rescale_row (e one) he (hl i) (hu i) (w (label i) i) (hw _ _ (hm i))
    refine ⟨z, hz, funext fun j ↦ ?_⟩
    rw [groups, ← hsum j]
    apply Finset.sum_congr rfl
    intro i hi
    have hij : label i = j := (Finset.mem_filter.mp hi).2
    simpa [hij] using hzw i

/-- The weights for the two exchange sums are one. Common and outside rows have the
coefficients of the common term in both centered updates. -/
def rowGroup [DecidableEq I] (S F : Finset I) (i : I) : Fin 3 :=
  if i ∈ S then (if i ∈ F then 2 else 0) else (if i ∈ F then 1 else 2)

def rowScale [DecidableEq I] (a b : ℝ) (S F : Finset I) (i : I) : ℝ :=
  if i ∈ S then (if i ∈ F then a else 1) else (if i ∈ F then 1 else b)

private theorem update_groups (a b : ℝ) (label : I → Fin 3) (c : I → ℝ) (z : I → E) :
    update a b (groups label c z) =
      ∑ i, ((if label i = 0 then a else if label i = 1 then b else 1) * c i) • z i := by
  simp only [update, groups, members, Finset.sum_filter, Finset.smul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  generalize label i = j
  fin_cases j <;> simp [smul_smul]

/-- These are the two actual centered updates for equal-cardinality sets. -/
theorem centered_updates_eq_groups [LinearOrder I] (S F : Finset I) (hcard : F.card = S.card)
    (z : I → E) :
    let a := (S.card : ℝ)⁻¹ - (Fintype.card I : ℝ)⁻¹
    let b := -(Fintype.card I : ℝ)⁻¹
    let r := groups (rowGroup S F) (rowScale a b S F) z
    Conditioned.centered S z = update a b r ∧ Conditioned.centered F z = update b a r := by
  dsimp only
  simp only [← Conditioned.weighted_center, weightedMean, update_groups]
  constructor <;> apply Finset.sum_congr rfl <;> intro i _ <;>
    by_cases hi : i ∈ S <;> by_cases hj : i ∈ F <;>
    simp [rowGroup, rowScale, hi, hj, Conditioned.centerWeight, hcard]

end GradientSelection.Centered
