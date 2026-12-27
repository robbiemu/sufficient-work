module

public import CalibrationInformation.Normal.Upper.Counting.Minima
public import CalibrationInformation.Normal.Upper.Counting.Strict
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Closed moments for ordered gain words. On the top face, one copy of
the maximal digit is forced. The other 75 positions contribute their mean. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Upper

open Finset

open Counting

theorem ordered_inner (n : ℕ) : (Counting.inner true n).card = (n+75).choose 76 := by
  cases n with
  | zero =>
    rw [inner_zero,card_empty,Nat.choose_eq_zero_of_lt (by decide : 0+75 < 76)]
  | succ n =>
    rw [inner_succ,card_map,ordered_count]

theorem ordered_face (n : ℕ) : (wordSet true true n).card = (n+75).choose 75 := by
  have h := partition_count true n
  rw [ordered_count,ordered_inner] at h
  have e := Nat.choose_succ_succ (n+75) 75
  change (n+76).choose 76 = (n+75).choose 75 + (n+75).choose 76 at e
  omega

private theorem digit_balance (n a b t : ℕ)
    (hp : 76 * (n-1) * a + 2 * t = 76 * n * (a+b)) (hr : a*76 = b*n)
    (hz : n = 0 → a = 0) : t = 75*n*b/2 + n*b := by
  have ha : (n-1)*a + a = n*a := by
    by_cases h : n = 0
    · simp [hz h]
    rw [← Nat.succ_mul,show (n-1).succ = n by omega]
  have h : 2*t = 75*n*b + 2*(n*b) := by
    nlinarith only [hp,hr,ha]
  omega

theorem ordered_digits (n : ℕ) : (∑ w ∈ wordSet true true n, digitSum w) =
    75*n*(n+75).choose 75/2 + n*(n+75).choose 75 := by
  have h := partition_sum true n
  rw [← partition_count,ordered_inner,ordered_face] at h
  have e := Nat.choose_succ_right_eq (n+75) 75
  rw [Nat.add_sub_cancel] at e
  apply digit_balance _ _ _ _ h e
  intro hzero
  subst n
  exact Nat.choose_eq_zero_of_lt (by decide : 0+75 < 76)

theorem ordered_moments : MomentFormula true := by
  intro face n
  have h := full_sum true n
  rw [ordered_count] at h
  cases face with
  | false =>
    simp only [wordMoments,expectedMoments,orderedMoments,Bool.false_eq_true,
      ite_false,ite_true,ordered_count,← h,Nat.mul_div_cancel_left _ (by decide : 0 < 2),
      Nat.add_zero]
  | true =>
    simp only [wordMoments,expectedMoments,orderedMoments,ite_true,
      ordered_face,ordered_digits,minimum_sum,ordered_inner]

end CalibrationInformation.Normal.Upper
