module

public import SharedAxes.Gap.Single
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Three upper bounds on the nuclear norm of a single off-diagonal
outer product. They give the sharp factor 1 + √2 without normalizing a zero vector. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

private theorem twice_slot (x : Fin m → ℝ) {a : ℝ} (ha : 0 ≤ a)
    (bound : ∀ y, energy y = 1 → (x ⬝ᵥ y)^2 - energy (rowscale x y) ≤ a) :
    nuclearNorm (cross x) ≤ 2*a := by
  obtain ⟨P,d,hd,hzero,hn⟩ := cross_eigenvalues x
  rw [hn]
  by_cases h : ∃ i, 0 < d i
  · obtain ⟨i,hi⟩ := h
    have he (j) : |d j| = (if i = j then 2*d i else 0) - d j := by
      by_cases eq : i = j
      · subst j
        rw [abs_of_pos hi,ite_eq_left rfl]
        ring
      · have hn : d j ≤ 0 := le_of_not_gt (fun hj ↦ eq (one_positive hd hi hj))
        simp [eq,abs_of_nonpos hn]
    simp only [he,sum_sub_distrib,hzero,sub_zero,sum_ite_eq,mem_univ,↓reduceIte]
    rw [diagonal_slot hd]
    exact mul_le_mul_of_nonneg_left (bound _ (axis_unit _ _)) (by norm_num)
  · push Not at h
    simp only [fun j ↦ abs_of_nonpos (h j),sum_neg_distrib,hzero,neg_zero]
    positivity

private theorem entry_cross (x : Fin m → ℝ) : entrySum (cross x) = l1 x ^ 2 - energy x := by
  have he (i j) : |cross x i j| = |x i| * |x j| - if i = j then x i ^ 2 else 0 := by
    by_cases h : i = j
    · subst j
      simp [cross,off,vecMulVec_apply,← sq, sq_abs]
    · simp [cross,off,vecMulVec_apply,h,abs_mul]
  simp only [entrySum,he,sum_sub_distrib,sum_ite_eq,mem_univ,↓reduceIte,
    ← Finset.mul_sum,← Finset.sum_mul,l1,energy,sq]

theorem three_bounds (x : Fin m → ℝ) :
    nuclearNorm (cross x) ≤ l1 x ^ 2 - len x ^ 2 ∧
    nuclearNorm (cross x) ≤ l1 x ^ 2 / 2 ∧
    nuclearNorm (cross x) ≤ 2 * len x ^ 2 := by
  rw [len_sq]
  refine ⟨(nuclear_le_entries _).trans_eq (entry_cross x),?_,?_⟩
  · rw [show l1 x ^ 2 / 2 = 2 * (l1 x ^ 2 / 4) by ring]
    refine twice_slot _ (by positivity) fun y hy ↦ ?_
    simpa [hy] using half_bound x y
  · refine twice_slot _ (energy_nn _) fun y hy ↦ ?_
    refine (sub_le_self _ (energy_nn _)).trans ?_
    have h := sum_mul_sq_le_sq_mul_sq univ x y
    change _ ≤ energy x * energy y at h
    rw [hy,mul_one] at h
    exact h

def beta := Real.sqrt 2 - 1

theorem beta_pos : 0 < beta := by
  unfold beta
  nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2),Real.sqrt_nonneg (2:ℝ)]

private theorem interpolate {u a z : ℝ} (ha : 0 ≤ a) (hau : a ≤ u)
    (h₁ : z ≤ u^2 - a^2) (h₂ : z ≤ u^2 / 2) (h₃ : z ≤ 2 * a^2) :
    z ≤ (1 + Real.sqrt 2) * a * (u-a) := by
  have hsq := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  rcases le_total u (Real.sqrt 2 * a) with h|h
  · refine h₁.trans ?_
    nlinarith only [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hau)]
  rcases le_total u (2*a) with k|k
  · have hl : u ≤ (2+Real.sqrt 2) * a := by nlinarith [mul_nonneg (Real.sqrt_nonneg 2) ha]
    refine h₂.trans ?_
    nlinarith only [congrArg (· * a^2) hsq, mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hl)]
  · refine h₃.trans ?_
    have hb : 2 ≤ 1 + Real.sqrt 2 := by linarith [show 0 < Real.sqrt 2 - 1 from beta_pos]
    rw [show 2*a^2 = (2*a)*a by ring]
    exact mul_le_mul (mul_le_mul_of_nonneg_right hb ha) (by linarith) ha (by positivity)

theorem column_estimate (x : Fin m → ℝ) :
    beta * nuclearNorm (cross x) ≤ len x * (l1 x - len x) := by
  obtain ⟨h₁,h₂,h₃⟩ := three_bounds x
  refine (mul_le_mul_of_nonneg_left (interpolate (len_nn x) (len_le_l1 x) h₁ h₂ h₃)
    beta_pos.le).trans_eq ?_
  have eq : beta * (1 + Real.sqrt 2) = 1 := by
    unfold beta
    nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  rw [← mul_assoc,← mul_assoc,eq,one_mul]

end SharedAxes.Gap
