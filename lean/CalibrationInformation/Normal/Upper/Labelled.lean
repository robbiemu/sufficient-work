module

public import CalibrationInformation.Normal.Upper.Counting.Minima
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Closed moments for labelled gain words and for their top face. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Upper

open Finset

open Counting

theorem labelled_count (n : ℕ) : (wordSet false false n).card = (n+1)^76 := by
  classical
  have e : wordSet false false n = univ := by ext; simp [full_mem]
  rw [e,card_univ]
  simp only [Word,Fintype.card_fun,Fintype.card_fin]

theorem labelled_inner (n : ℕ) : (Counting.inner false n).card = n^76 := by
  cases n with
  | zero => rw [inner_zero,card_empty]; rfl
  | succ n => rw [inner_succ,card_map,labelled_count]

theorem labelled_face (n : ℕ) : (wordSet false true n).card = (n+1)^76 - n^76 := by
  have h := partition_count false n
  rw [labelled_count,labelled_inner] at h
  exact Nat.eq_sub_of_add_eq' h

theorem labelled_digits (n : ℕ) : (∑ w ∈ wordSet false true n, digitSum w) =
    76 * (n*(n+1)^76 - (n-1)*n^76)/2 := by
  have h := partition_sum false n
  rw [labelled_count,labelled_inner] at h
  rw [Nat.mul_sub,← Nat.mul_assoc,← Nat.mul_assoc,← h,Nat.add_sub_cancel_left,
    Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem labelled_moments : MomentFormula false := by
  intro face n
  have h := full_sum false n
  rw [labelled_count] at h
  cases face with
  | false =>
    simp only [wordMoments,expectedMoments,labelledMoments,Bool.false_eq_true,
      ite_false,labelled_count,← h,Nat.mul_div_cancel_left _ (by decide : 0 < 2)]
  | true =>
    simp only [wordMoments,expectedMoments,labelledMoments,Bool.false_eq_true,
      ite_false,ite_true,labelled_face,labelled_digits,minimum_sum,labelled_inner]

end CalibrationInformation.Normal.Upper
