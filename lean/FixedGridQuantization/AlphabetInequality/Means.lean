module

public import FixedGridQuantization.AlphabetInequality.MomentEstimates
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Uniform means of the five moments in the alphabet inequality. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization.AlphabetInequality

variable {n : Type*} [Fintype n]

def TernaryVector (u : n → ℝ) : Prop :=
  ∀ i, u i = -1 ∨ u i = 0 ∨ u i = 1

noncomputable def avg (u : n → ℝ) : ℝ := (∑ i, u i) / Fintype.card n

@[simp] theorem avg_add (u v : n → ℝ) : avg (fun i ↦ u i + v i) = avg u + avg v := by
  simp only [avg, Finset.sum_add_distrib, add_div]

@[simp] theorem avg_sub (u v : n → ℝ) : avg (fun i ↦ u i - v i) = avg u - avg v := by
  simp only [avg, Finset.sum_sub_distrib, sub_div]

@[simp] theorem avg_mul_left (r : ℝ) (u : n → ℝ) :
    avg (fun i ↦ r * u i) = r * avg u := by
  simp only [avg, ← Finset.mul_sum, mul_div_assoc]

@[simp] theorem avg_neg (u : n → ℝ) : avg (fun i ↦ -u i) = -avg u := by
  simp only [avg, Finset.sum_neg_distrib, neg_div]

theorem avg_le (u v : n → ℝ) (h : ∀ i, u i ≤ v i) : avg u ≤ avg v :=
  div_le_div_of_nonneg_right (Finset.sum_le_sum (fun i _ ↦ h i)) (Nat.cast_nonneg _)

@[simp] theorem avg_const [Nonempty n] (r : ℝ) : avg (fun _ : n ↦ r) = r := by
  have hk : (Fintype.card n : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  simp [avg, mul_div_cancel_left₀, hk]

theorem avg_squares_nonneg (u : n → ℝ) : 0 ≤ avg (fun i ↦ u i ^ 2) :=
  div_nonneg (Finset.sum_nonneg (fun _ _ ↦ sq_nonneg _)) (Nat.cast_nonneg _)

theorem avg_le_avg_squares (u : n → ℝ) (hu : TernaryVector u) :
    avg u ≤ avg (fun i ↦ u i ^ 2) := by
  apply avg_le
  exact fun i ↦ by rcases hu i with h | h | h <;> rw [h] <;> norm_num

theorem avg_products_ge [Nonempty n] (u v : n → ℝ) :
    -√(avg (fun i ↦ u i ^ 2) * avg (fun i ↦ v i ^ 2)) ≤ avg (fun i ↦ u i * v i) := by
  let k : ℝ := Fintype.card n
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  let p := avg (fun i ↦ u i ^ 2)
  let q := avg (fun i ↦ v i ^ 2)
  have hp : 0 ≤ p := avg_squares_nonneg _
  have hq : 0 ≤ q := avg_squares_nonneg _
  have hps : ∑ i, u i ^ 2 = k * p := by dsimp [p, avg, k]; field_simp [hk.ne']
  have hqs : ∑ i, v i ^ 2 = k * q := by dsimp [q, avg, k]; field_simp [hk.ne']
  have h := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun i ↦ -u i) v
  simp only [neg_mul, neg_sq, Finset.sum_neg_distrib] at h
  rw [hps, hqs, Real.sqrt_mul hk.le, Real.sqrt_mul hk.le] at h
  have hR : (√k * √p) * (√k * √q) = k * √(p * q) := by
    rw [Real.sqrt_mul hp]
    calc
      _ = (√k * √k) * (√p * √q) := by ring
      _ = _ := by rw [Real.mul_self_sqrt hk.le]
  rw [hR] at h
  change -√(p * q) ≤ (∑ i, u i * v i) / k
  apply (le_div_iff₀ hk).2
  nlinarith [mul_comm k (√(p * q))]

end FixedGridQuantization.AlphabetInequality
