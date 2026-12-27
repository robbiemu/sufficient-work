module

public import SharedAxes.PrivateAxes
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

/-! Place the longer row and the shorter row's orthogonal residual on private axes. -/

@[expose] public section

namespace SharedAxes.Plane.Private

open Matrix Finset

/-- Orthogonalize the second row against the first, align the resulting rows,
then add back the parallel component. The construction allows a zero residual. -/
theorem align {n : ℕ} (R : Matrix (Fin 2) (Fin n) ℝ) (i j : Fin 2)
    {c area : ℝ} (hc : 0 < c) (ha : 0 ≤ area) (hii : gram R i i = c ^ 2)
    (hdet : gram R i i * gram R j j - (gram R i j) ^ 2 = area ^ 2) :
    ∃ Q : Axes n, (∑ k, |(R * Q.val) i k|) + (∑ k, |(R * Q.val) j k|) ≤
      c + (area + |gram R i j|) / c := by
  let x := R i
  let y := R j
  let s := gram R i j / c ^ 2
  let z := y - s • x
  have hxx : x ⬝ᵥ x = c ^ 2 := hii
  have hxy : x ⬝ᵥ y = gram R i j := rfl
  have hscale_sq : s * c ^ 2 = gram R i j := div_mul_cancel₀ _ (pow_ne_zero _ hc.ne')
  have hxz : x ⬝ᵥ z = 0 := by
    change x ⬝ᵥ (y - s • x) = 0
    rw [dotProduct_sub, dotProduct_smul, smul_eq_mul, hxx, hxy, hscale_sq, sub_self]
  have hzz : z ⬝ᵥ z = (area / c) ^ 2 := calc
    z ⬝ᵥ z = y ⬝ᵥ z - s * (x ⬝ᵥ z) :=
      (sub_dotProduct _ _ _).trans (by rw [smul_dotProduct, smul_eq_mul])
    _ = gram R j j - s * gram R i j := by
      rw [hxz, mul_zero, sub_zero]
      change y ⬝ᵥ (y - s • x) = _
      rw [dotProduct_sub, dotProduct_smul, smul_eq_mul, dotProduct_comm y x, hxy]
      rfl
    _ = (area / c) ^ 2 := by
      dsimp only [s]
      rw [div_pow]
      field_simp [hc.ne']
      rw [hii] at hdet
      nlinarith only [hdet]
  let T : Matrix (Fin 2) (Fin n) ℝ := ![x, z]
  have hd : (gram T).IsDiag := by
    intro p q hpq
    fin_cases p <;> fin_cases q <;>
      first | exact (hpq rfl).elim | exact hxz | exact (dotProduct_comm z x).trans hxz
  obtain ⟨Q, _, hcoord⟩ := align_orthogonal_rows T hd
  have hnorm (p : Fin 2) : ‖rowVector T p‖ ^ 2 = T p ⬝ᵥ T p :=
    (real_inner_self_eq_norm_sq _).symm.trans (row_inner T p p)
  have hlong : (∑ k, |(R * Q.val) i k|) = c :=
    (hcoord 0).trans ((sq_eq_sq₀ (norm_nonneg _) hc.le).mp ((hnorm 0).trans hxx))
  have hres : (∑ k, |(T * Q.val) 1 k|) = area / c :=
    (hcoord 1).trans ((sq_eq_sq₀ (norm_nonneg _) (div_nonneg ha hc.le)).mp ((hnorm 1).trans hzz))
  have hdecomp : (T * Q.val) 1 = (R * Q.val) j - s • (R * Q.val) i := by
    change (y - s • x) ᵥ* Q.val = (y ᵥ* Q.val) - s • (x ᵥ* Q.val)
    rw [sub_vecMul, smul_vecMul]
  have hshort : (∑ k, |(R * Q.val) j k|) ≤ area / c + |s| * c := calc
    _ ≤ ∑ k, (|(T * Q.val) 1 k| + |s| * |(R * Q.val) i k|) := by
      apply sum_le_sum
      intro k _
      have hk : (T * Q.val) 1 k = (R * Q.val) j k - s * (R * Q.val) i k := congrFun hdecomp k
      calc
        _ = |(T * Q.val) 1 k + s * (R * Q.val) i k| :=
          congrArg abs (eq_sub_iff_add_eq.mp hk).symm
        _ ≤ _ := by
          simpa only [abs_mul] using abs_add_le ((T * Q.val) 1 k) (s * (R * Q.val) i k)
    _ = _ := by rw [sum_add_distrib, ← mul_sum, hlong, hres]
  have hscale : |s| * c = |gram R i j| / c := by
    dsimp only [s]
    rw [abs_div, abs_of_pos (sq_pos_of_pos hc)]
    field_simp
  refine ⟨Q, ?_⟩
  rw [hlong, add_div, ← hscale]
  exact add_le_add le_rfl hshort

end SharedAxes.Plane.Private
