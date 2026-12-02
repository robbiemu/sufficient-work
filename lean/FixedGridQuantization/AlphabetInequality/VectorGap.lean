module

public import FixedGridQuantization.AlphabetInequality.BinaryReduction
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The five-moment inequality for all signed ternary vectors. -/

@[expose] public section

namespace FixedGridQuantization.AlphabetInequality

variable {n : Type*} [Fintype n] [Nonempty n]

private theorem nonneg_of_nonnegative_averages (u v : n → ℝ)
    (hu : TernaryVector u) (hv : TernaryVector v) (ha : 0 ≤ avg u) (hb : 0 ≤ avg v) :
    0 ≤ vectorGap u v := by
  by_cases hB : 3 ≤ 8 * avg v + 4 * avg (fun i ↦ v i ^ 2)
  · exact vectorGap_nonneg_of_signRemoval u v hu hv hB
  by_cases hA : 3 ≤ 8 * avg u + 4 * avg (fun i ↦ u i ^ 2)
  · rw [vectorGap_comm]
    exact vectorGap_nonneg_of_signRemoval v u hv hu hA
  exact deficitMoment_nonneg_of_small ha hb (avg_le_avg_squares u hu) (avg_le_avg_squares v hv)
    (avg_products_ge u v) (le_of_lt (lt_of_not_ge hA)) (le_of_lt (lt_of_not_ge hB))

theorem vectorGap_nonneg (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v) :
    0 ≤ vectorGap u v := by
  by_cases h : avg u * avg v ≤ 0
  · exact deficitMoment_nonneg_of_nonpos h (avg_squares_nonneg _) (avg_squares_nonneg _)
      (avg_products_ge u v)
  have hp : 0 < avg u * avg v := lt_of_not_ge h
  rcases mul_pos_iff.mp hp with ⟨ha, hb⟩ | ⟨ha, hb⟩
  · exact nonneg_of_nonnegative_averages u v hu hv ha.le hb.le
  · have negate (w : n → ℝ) (hw : TernaryVector w) : TernaryVector (fun i ↦ -w i) := by
      intro i
      rcases hw i with h | h | h <;> norm_num [h]
    have he : vectorGap (fun i ↦ -u i) (fun i ↦ -v i) = vectorGap u v := by
      unfold vectorGap deficitMoment
      simp only [avg_neg, neg_sq, neg_mul_neg]
      ring
    rw [← he]
    exact nonneg_of_nonnegative_averages _ _ (negate _ hu) (negate _ hv)
      (by simpa only [avg_neg, neg_nonneg] using ha.le) (by simpa only [avg_neg, neg_nonneg] using hb.le)

end FixedGridQuantization.AlphabetInequality
