module

public import GaugeFloors.PositiveFactorCompactness.Existence
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Exact channel balancing for stochastic endpoint probabilities. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors.EndpointCoupling

open FixedGridQuantization

variable {n : Type*} [Fintype n] [Nonempty n]

theorem balance_positive_floor (K : Matrix n n ℝ) {t : ℝ}
    (h : FeasiblePositiveFloor K t) :
    ∃ X Y : Matrix n n ℝ, X * Y = K ∧
      (∀ i j, √t ≤ X i j) ∧ (∀ i j, √t ≤ Y i j) := by
  obtain ⟨P, Q, hPQ, hP, hQ, hf⟩ := h
  have hxmin (j : n) : ∃ i, ∀ l, P i j ≤ P l j := Finite.exists_min (fun i ↦ P i j)
  have hymin (j : n) : ∃ l, ∀ i, Q j l ≤ Q j i := Finite.exists_min (fun l ↦ Q j l)
  choose iP hiP using hxmin
  choose iQ hiQ using hymin
  let x (j : n) := P (iP j) j
  let y (j : n) := Q j (iQ j)
  have hx (j : n) : 0 < x j := hP _ _
  have hy (j : n) : 0 < y j := hQ _ _
  let g (j : n) := √(x j * y j)
  have hg (j : n) : 0 < g j := Real.sqrt_pos.mpr (mul_pos (hx j) (hy j))
  let s (j : n) := g j / x j
  have hs (j : n) : 0 < s j := div_pos (hg j) (hx j)
  have hxg (j : n) : s j * x j = g j := div_mul_cancel₀ _ (hx j).ne'
  have hyg (j : n) : y j / s j = g j := by
    apply (div_eq_iff (hs j).ne').2
    change y j = g j * (g j / x j)
    rw [← mul_div_assoc, ← pow_two, show g j ^ 2 = x j * y j from Real.sq_sqrt (mul_nonneg (hx j).le (hy j).le)]
    field_simp [(hx j).ne']
  have hĝ (j : n) : √t ≤ g j := Real.sqrt_le_sqrt (hf (iP j) j (iQ j))
  let X : Matrix n n ℝ := Matrix.of fun i j ↦ s j * P i j
  let Y : Matrix n n ℝ := Matrix.of fun j l ↦ Q j l / s j
  refine ⟨X, Y, ?_, ?_, ?_⟩
  · rw [← hPQ]
    ext i l
    rw [Matrix.mul_apply, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    change s j * P i j * (Q j l / s j) = _
    field_simp [(hs j).ne']
  · intro i j
    change √t ≤ s j * P i j
    exact (hĝ j).trans (by
      change g j ≤ s j * P i j
      rw [← hxg j]
      exact mul_le_mul_of_nonneg_left (hiP j i) (hs j).le)
  · intro j l
    change √t ≤ Q j l / s j
    exact (hĝ j).trans (hyg j ▸ div_le_div_of_nonneg_right (hiQ j l) (hs j).le)

end GaugeFloors.EndpointCoupling
