module

public import SharedAxes.Plane.Compression.Normal
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! One Householder reflection compresses three plane rows to two. -/

@[expose] public section

namespace SharedAxes.Plane.Compression

open Matrix Finset

private def without (j : Fin 3) (x : Fin 3 → ℝ) : Fin 2 → ℝ := x ∘ j.succAbove

private theorem without_dot (j : Fin 3) (x y : Fin 3 → ℝ) :
    without j x ⬝ᵥ without j y = x ⬝ᵥ y - x j * y j := by
  unfold dotProduct
  rw [Fin.sum_univ_succAbove (fun i ↦ x i * y i) j, add_sub_cancel_left]
  rfl

/-- On the plane perpendicular to `u`, this is reflection with normal `u + e_j`
followed by deletion of coordinate `j`, whose reflected entry is zero. -/
private noncomputable def reflectDrop (j : Fin 3) (u x : Fin 3 → ℝ) : Fin 2 → ℝ :=
  without j x - (x j / (1 + u j)) • without j u

private theorem reflectDrop_dot (j : Fin 3) (u x y : Fin 3 → ℝ)
    (hunit : u ⬝ᵥ u = 1) (hj : 0 ≤ u j) (hx : u ⬝ᵥ x = 0) (hy : u ⬝ᵥ y = 0) :
    reflectDrop j u x ⬝ᵥ reflectDrop j u y = x ⬝ᵥ y := by
  have hden : 1 + u j ≠ 0 := by linarith
  simp only [reflectDrop, sub_dotProduct, dotProduct_sub, smul_dotProduct, dotProduct_smul,
    smul_eq_mul, without_dot, dotProduct_comm x u, hx, hy, hunit]
  field_simp
  ring

/-- There are only two remaining coordinates. Each has magnitude at most the
pivot `u j ≤ 1`, so their combined magnitude is at most `2 * u j ≤ 1 + u j`. -/
private theorem reflectDrop_l1 (j : Fin 3) (u x : Fin 3 → ℝ)
    (hunit : u ⬝ᵥ u = 1) (hmax : ∀ i, |u i| ≤ u j) :
    (∑ i, |reflectDrop j u x i|) ≤ ∑ i, |x i| := by
  have hj : 0 ≤ u j := (abs_nonneg _).trans (hmax j)
  have hden : 0 < 1 + u j := by linarith
  have hsq : u j * u j ≤ u ⬝ᵥ u :=
    single_le_sum (f := fun i ↦ u i * u i) (fun i _ ↦ mul_self_nonneg _) (mem_univ j)
  have hone : u j ≤ 1 := by nlinarith only [hsq, hunit, sq_nonneg (u j - 1)]
  have hsum : (∑ i, |without j u i|) ≤ 1 + u j := by
    rw [Fin.sum_univ_two]
    exact (add_le_add (hmax (j.succAbove 0)) (hmax (j.succAbove 1))).trans
      (add_le_add hone le_rfl)
  have hchange : |x j / (1 + u j)| * (∑ i, |without j u i|) ≤ |x j| := by
    apply (mul_le_mul_of_nonneg_left hsum (abs_nonneg _)).trans_eq
    rw [abs_div, abs_of_pos hden, div_mul_cancel₀ _ hden.ne']
  calc
    (∑ i, |reflectDrop j u x i|) ≤
        ∑ i, (|without j x i| + |x j / (1 + u j)| * |without j u i|) := by
      apply sum_le_sum
      intro i _
      simpa only [reflectDrop, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, abs_mul]
        using abs_sub (without j x i) (x j / (1 + u j) * without j u i)
    _ = (∑ i, |without j x i|) + |x j / (1 + u j)| * (∑ i, |without j u i|) := by
      rw [sum_add_distrib, mul_sum]
    _ ≤ (∑ i, |without j x i|) + |x j| := add_le_add le_rfl hchange
    _ = ∑ i, |x i| := by rw [Fin.sum_univ_succAbove (fun i ↦ |x i|) j, add_comm]; rfl

/-- Replace any three rows by two with the same column Gram and with no larger
absolute coordinate sum on any vector in the domain. -/
theorem three_rows (U : Matrix (Fin 3) (Fin 2) ℝ) :
    ∃ V : Matrix (Fin 2) (Fin 2) ℝ, Vᵀ * V = Uᵀ * U ∧
      ∀ z : Fin 2 → ℝ, (∑ i, |(V *ᵥ z) i|) ≤ ∑ i, |(U *ᵥ z) i| := by
  obtain ⟨u, j, hunit, hU, hmax⟩ := exists_pivot_normal U
  let V : Matrix (Fin 2) (Fin 2) ℝ := fun i p ↦ reflectDrop j u (U.col p) i
  have hcol (p : Fin 2) : u ⬝ᵥ U.col p = 0 := congrFun hU p
  refine ⟨V, ?_, fun z ↦ ?_⟩
  · ext p q
    exact reflectDrop_dot j u _ _ hunit ((abs_nonneg _).trans (hmax j)) (hcol p) (hcol q)
  · have he : V *ᵥ z = reflectDrop j u (U *ᵥ z) := by
      ext i
      simp only [V, reflectDrop, without, mulVec, dotProduct, Fin.sum_univ_two,
        Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Function.comp_apply, col_apply]
      ring
    rw [he]
    exact reflectDrop_l1 j u _ hunit hmax

end SharedAxes.Plane.Compression
