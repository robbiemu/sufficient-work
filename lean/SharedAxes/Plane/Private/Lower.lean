module

public import SharedAxes.Plane.Compression
public import SharedAxes.Plane.Private.Planar
import Mathlib.Tactic.Ring

/-! Compress the two rows to plane coordinates before applying the scalar bound. -/

@[expose] public section

namespace SharedAxes.Plane.Private

open Matrix Finset

/-- The two-coordinate estimate gives a lower bound in every private width:
compression preserves the whole row Gram and decreases each row's absolute sum. -/
theorem lower {n : ℕ} (R : Matrix (Fin 2) (Fin n) ℝ) (i j : Fin 2)
    {c area : ℝ} (hc : 0 < c) (ha : 0 ≤ area) (hii : gram R i i = c ^ 2)
    (he : gram R j j ≤ c ^ 2)
    (hdet : gram R i i * gram R j j - (gram R i j) ^ 2 = area ^ 2) :
    c + (area + |gram R i j|) / c ≤ (∑ k, |R i k|) + ∑ k, |R j k| := by
  obtain ⟨V, hgram, hsums⟩ := two_rows Rᵀ
  have hd (p q : Fin 2) : V 0 p * V 0 q + V 1 p * V 1 q = gram R p q := by
    simpa only [transpose_transpose, Matrix.mul_apply, transpose_apply, Fin.sum_univ_two, gram]
      using congrFun (congrFun hgram p) q
  have hlong : V 0 i ^ 2 + V 1 i ^ 2 = c ^ 2 := by
    simpa only [sq] using (hd i i).trans hii
  have hshort : V 0 j ^ 2 + V 1 j ^ 2 ≤ c ^ 2 := by
    simpa only [sq] using (hd j j).trans_le he
  have harea : |V 0 i * V 1 j - V 1 i * V 0 j| = area := by
    apply ((sq_eq_sq_iff_abs_eq_abs _ _).mp ?_).trans (abs_of_nonneg ha)
    rw [← hdet, ← hd i i, ← hd j j, ← hd i j]
    ring
  have hrow (p : Fin 2) : |V 0 p| + |V 1 p| ≤ ∑ k, |R p k| := by
    simpa only [mulVec_single_one, col_apply, transpose_apply, Fin.sum_univ_two]
      using hsums (Pi.single p 1)
  have h := planar_bound _ _ _ _ hc.le hlong hshort
  rw [hd i j, harea] at h
  refine le_trans ?_ (add_le_add (hrow i) (hrow j))
  rw [← le_sub_iff_add_le', div_le_iff₀ hc, mul_comm _ c]
  exact (add_comm _ _).le.trans h

end SharedAxes.Plane.Private
