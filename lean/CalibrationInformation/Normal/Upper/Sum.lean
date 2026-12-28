module

public import CalibrationInformation.Normal.Upper.Selection
public import Mathlib.Order.Interval.Finset.Nat
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-! Sum a frozen affine law over its words and its contiguous shift interval.
Pairing each shift with its reflection in the interval gives the midpoint
identity without any divisibility convention. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

private theorem interval_card (a b : ℕ) (hab : a ≤ b) :
    ((Icc a b).card : ℤ) = (b : ℤ)-a+1 := by rw [Nat.card_Icc]; omega

private theorem midpoint (a b : ℕ) (hab : a ≤ b) :
    2*(∑ s ∈ Icc a b, (s : ℤ)) = ((b : ℤ)-a+1)*((a : ℤ)+b) := by
  have mirror : (∑ s ∈ Icc a b, ((a+b-s : ℕ) : ℤ)) = ∑ s ∈ Icc a b, (s : ℤ) := by
    apply sum_bij' (fun s _ ↦ a+b-s) (fun s _ ↦ a+b-s) <;> intros <;>
      simp_all only [mem_Icc] <;> omega
  calc
    _ = (∑ s ∈ Icc a b, (s : ℤ)) + ∑ s ∈ Icc a b, ((a+b-s : ℕ) : ℤ) := by rw [mirror]; ring
    _ = ∑ _s ∈ Icc a b, ((a : ℤ)+b) := by
      rw [← sum_add_distrib]
      apply sum_congr rfl
      intro s hs
      obtain ⟨_,h⟩ := mem_Icc.mp hs
      omega
    _ = _ := by simp only [sum_const,nsmul_eq_mul,interval_card a b hab]

private theorem word_sum (sorted face : Bool) (l : Line) (hf : face = false → l.smallest = 0)
    (s : ℕ) : let m := wordMoments sorted face topDigit
    (∑ w ∈ wordSet sorted face topDigit, l.atWord s w) =
      (l.base*m.count + l.digits*m.digits + l.smallest*m.minima) +
      (l.shift*m.count)*(s : ℤ) := by
  dsimp only
  cases face
  · have h := hf rfl
    simp only [Line.atWord,wordMoments,Bool.false_eq_true,↓reduceIte,h,zero_mul,add_zero,
      sum_add_distrib,sum_const,nsmul_eq_mul,Nat.cast_sum,← mul_sum]
    ring
  · simp only [Line.atWord,wordMoments,↓reduceIte,
      sum_add_distrib,sum_const,nsmul_eq_mul,Nat.cast_sum,← mul_sum]
    ring

theorem summed_bin (sorted t : Bool) (b : Bin) :
    2*(∑ s ∈ Icc (left b) (right b), ∑ w ∈ wordSet sorted (face b) topDigit,
      (allocation t b).atWord s w) =
    groupMass b (allocation t b) (wordMoments sorted (face b) topDigit) := by
  let l := allocation t b
  let m := wordMoments sorted (face b) topDigit
  let a := left b
  let d := right b
  have ha : a ≤ d := endpoints b
  have hs := word_sum sorted (face b) l (unused_minimum t b)
  change 2*(∑ s ∈ Icc a d, ∑ w ∈ wordSet sorted (face b) topDigit, l.atWord s w) = _
  simp_rw [hs]
  change 2*(∑ s ∈ Icc a d,
    ((l.base*m.count+l.digits*m.digits+l.smallest*m.minima)+(l.shift*m.count)*(s : ℤ))) =
    ((d : ℤ)-a+1)*(2*l.base*m.count + l.shift*m.count*((a : ℤ)+d) +
      2*l.digits*m.digits + 2*l.smallest*m.minima)
  rw [sum_add_distrib, sum_const,nsmul_eq_mul,interval_card _ _ ha, ← mul_sum]
  linear_combination l.shift*(m.count : ℤ) * midpoint a d ha

end CalibrationInformation.Normal.Upper
