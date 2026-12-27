module

public import SharedAxes.Geometry.Nuclear
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The column estimate. Two bounds on xxᵀ minus its diagonal follow from
ordinary and weighted Cauchy–Schwarz, respectively. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

def l1 (x : Fin m → ℝ) := ∑ i, |x i|
def energy (x : Fin m → ℝ) := ∑ i, (x i)^2
def len (x : Fin m → ℝ) := Real.sqrt (energy x)

theorem energy_nn (x : Fin m → ℝ) : 0 ≤ energy x :=
  sum_nonneg fun _ _ ↦ sq_nonneg _

theorem len_nn (x : Fin m → ℝ) : 0 ≤ len x := Real.sqrt_nonneg _

theorem len_sq (x : Fin m → ℝ) : len x ^ 2 = energy x := Real.sq_sqrt (energy_nn x)

theorem len_euclidean (x : Fin m → ℝ) : len x = ‖WithLp.toLp 2 x‖ := by
  simp [len,energy,EuclideanSpace.norm_eq]

theorem dot_energy (x : Fin m → ℝ) : x ⬝ᵥ x = energy x := by simp only [dotProduct,energy,sq]

theorem l1_nn (x : Fin m → ℝ) : 0 ≤ l1 x := sum_nonneg fun _ _ ↦ abs_nonneg _

theorem len_le_l1 (x : Fin m → ℝ) : len x ≤ l1 x := by
  apply le_of_sq_le_sq _ (l1_nn x)
  rw [len_sq,energy,pow_two (l1 x)]
  conv_rhs => lhs; unfold l1
  rw [Finset.sum_mul]
  exact sum_le_sum fun i _ ↦ by
    have h : |x i| ≤ l1 x := single_le_sum (fun j _ ↦ abs_nonneg (x j)) (mem_univ i)
    rw [← sq_abs,pow_two]
    exact mul_le_mul_of_nonneg_left h (abs_nonneg _)

theorem dot_bound (x y : Fin m → ℝ) : x ⬝ᵥ y ≤ len x * len y := by
  apply le_of_sq_le_sq _ (mul_nonneg (len_nn _) (len_nn _))
  rw [mul_pow,len_sq,len_sq]
  exact sum_mul_sq_le_sq_mul_sq _ _ _

def rowscale (x y : Fin m → ℝ) (i : Fin m) := x i * y i

private theorem weighted (x y : Fin m → ℝ) :
    (x ⬝ᵥ y)^2 ≤ l1 x * ∑ i, |x i| * (y i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq univ (fun i ↦ Real.sqrt |x i|)
    (fun i ↦ Real.sqrt |x i| * |y i|)
  simp only [mul_pow,← mul_assoc,← sq,Real.sq_sqrt (abs_nonneg _),sq_abs] at h
  have habs : |x ⬝ᵥ y| ≤ ∑ i, |x i| * |y i| := by
    simpa only [dotProduct,abs_mul] using abs_sum_le_sum_abs (fun i ↦ x i * y i) univ
  exact (by rw [← sq_abs]; exact (pow_le_pow_left₀ (abs_nonneg _) habs 2).trans h)

/-- The off-diagonal quadratic form is bounded above by the squared entry sum
divided by four on unit vectors. -/
theorem half_bound (x y : Fin m → ℝ) :
    (x ⬝ᵥ y)^2 - energy (rowscale x y) ≤ (l1 x)^2 / 4 * energy y := by
  refine (sub_le_sub (weighted x y) le_rfl).trans ?_
  unfold energy rowscale
  rw [Finset.mul_sum,Finset.mul_sum,← Finset.sum_sub_distrib]
  apply sum_le_sum
  intro i _
  rw [mul_pow, ← sq_abs (x i)]
  nlinarith only [mul_nonneg (sq_nonneg (l1 x - 2*|x i|)) (sq_nonneg (y i))]

end SharedAxes.Gap
