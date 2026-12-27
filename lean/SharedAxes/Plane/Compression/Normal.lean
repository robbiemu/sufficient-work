module

public import SharedAxes.Bases
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

/-! Three rows in the plane have a common unit normal in their output coordinates. -/

@[expose] public section

namespace SharedAxes.Plane.Compression

open Matrix Finset

private theorem exists_unit_normal (U : Matrix (Fin 3) (Fin 2) ℝ) :
    ∃ u : Fin 3 → ℝ, u ⬝ᵥ u = 1 ∧ u ᵥ* U = 0 := by
  have hdep : ¬LinearIndependent ℝ (fun i ↦ U i) := by
    intro h
    have hdim := h.fintype_card_le_finrank
    simp at hdim
  obtain ⟨v, hsum, k, hk⟩ := Fintype.not_linearIndependent_iff.mp hdep
  have hv : v ᵥ* U = 0 := (vecMul_eq_sum v U).trans hsum
  have hpos : 0 < v ⬝ᵥ v :=
    (mul_self_pos.mpr hk).trans_le
      (single_le_sum (f := fun i ↦ v i * v i) (fun i _ ↦ mul_self_nonneg _) (mem_univ k))
  let t := Real.sqrt (v ⬝ᵥ v)
  have ht : t ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hsq : t ^ 2 = v ⬝ᵥ v := Real.sq_sqrt hpos.le
  refine ⟨t⁻¹ • v, ?_, by rw [smul_vecMul, hv, smul_zero]⟩
  rw [smul_dotProduct, dotProduct_smul, smul_eq_mul, smul_eq_mul, ← hsq]
  field_simp

/-- Orient the normal so its largest coordinate in absolute value is positive.
The same normal is perpendicular to both columns, including in deficient rank. -/
theorem exists_pivot_normal (U : Matrix (Fin 3) (Fin 2) ℝ) :
    ∃ (u : Fin 3 → ℝ) (j : Fin 3),
      u ⬝ᵥ u = 1 ∧ u ᵥ* U = 0 ∧ ∀ i, |u i| ≤ u j := by
  obtain ⟨v, hv, hU⟩ := exists_unit_normal U
  obtain ⟨j, _, hm⟩ := exists_max_image univ (fun i ↦ |v i|) univ_nonempty
  by_cases hj : 0 ≤ v j
  · exact ⟨v, j, hv, hU, fun i ↦ (hm i (mem_univ i)).trans_eq (abs_of_nonneg hj)⟩
  · refine ⟨-v, j, by simp [hv], by rw [neg_vecMul, hU, neg_zero], fun i ↦ ?_⟩
    simpa only [Pi.neg_apply, abs_neg, ← abs_of_neg (lt_of_not_ge hj)] using hm i (mem_univ i)

end SharedAxes.Plane.Compression
