module

public import CalibrationInformation.Necessary.Sparse
import Mathlib.Tactic.Ring

/-! Evaluate the dot products of the full padded matrices. Summation over the
typed coordinate blocks leaves one local coordinate in each active row and
only the 84 offset fields in the designated spare row. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Sparse

open Finset

variable {g n : ℕ}

private theorem site_sum (f : Site g n → ℚ) : (∑ p, f p) =
    (∑ z : Common, f (.inl z)) + ((∑ q : Fin g × Local, f (.inr (.inl q))) +
    ((∑ s : OffsetSite, f (.inr (.inr (.inl s)))) + ∑ l : Fin n, f (.inr (.inr (.inr l))))) := by
  rw [Fintype.sum_sum_type f, Fintype.sum_sum_type (fun q ↦ f (.inr q)),
    Fintype.sum_sum_type (fun p ↦ f (.inr (.inr p)))]

private theorem common_target (a : Local) (j : Column) :
    (∑ s : Common, commonWeight a s * commonInput j s) = driveTarget a j := by
  cases a <;> cases j <;> decide +kernel +revert

private theorem common_estimate (on : Bool) (a : Local) (j : Column) :
    (∑ s : Common, wDecoded on a (commonWeight a s) * xDecoded j (commonInput j s)) =
      driveDecoded on a j := by cases on <;> cases a <;> cases j <;> decide +kernel +revert

private theorem act_at (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) (p : Site g n) :
    atCode (encode 127 127 (rawInput o x t j)) p = xDecoded j (rawInput o x t j p) := by
  simp only [atCode, encode, vectorPeak_nonempty, inputScale, xDecoded, decoded]

private theorem weight_at (on : Bool) (i : Fin g) (a : Local) (p : Site g n) :
    atCode (encode (if on then 7 else 8) 7 (activeWeight i a)) p =
      wDecoded on a (activeWeight i a p) := by
  simp only [atCode, encode, vectorPeak_nonempty, activePeak, wDecoded, wWord, divisor, decoded]

private theorem local_zero (on : Bool) (i : Fin g) (a : Local) (q : Fin g × Local) :
    wDecoded on a (activeWeight (n := n) i a (.inr (.inl q))) = 0 := by
  by_cases h : q = (i,a) <;> simp [activeWeight, h]

theorem active_target (o : OffsetRow) (x : Source g) (t : Bool) (i : Fin g) (r : ActiveRow)
    (j : Column) : (bank o g n).target x t i (.inl r) j =
      activeTarget t (x.1.1 i).val (chooseWord x.1 t i) (activeKind r) j := by
  change (∑ p : Site g n, activeWeight i (activeKind r) p * rawInput o x t j p) = _
  simp [Fintype.sum_sum_type, activeWeight, rawInput, ite_mul, common_target, activeTarget]

theorem active_estimate (o : OffsetRow) (x : Source g) (on t : Bool) (i : Fin g) (r : ActiveRow)
    (j : Column) : (bank o g n).estimate x on t i (.inl r) j = driveDecoded on (activeKind r) j := by
  simp only [Bank.estimate, bank, act_at, weight_at]
  rw [site_sum]
  simp only [local_zero, zero_mul, sum_const_zero, zero_add]
  simp only [activeWeight, rawInput, w_decoded_zero, zero_mul, sum_const_zero, add_zero, common_estimate]

private theorem spare_field (o : OffsetRow) (on : Bool) (p : Site g n) :
    atCode (encode (if on then 7 else 8) 7 (spareWeight o)) p =
      decoded 7 65504 (spareWeight o p) := by
  have hw : scaleWord (if on then 7 else 8) (2^127) = 31743 := by cases on <;> decide +kernel
  simp only [atCode, encode, vectorPeak_nonempty, sparePeak, hw, half_cap, decoded]

private theorem zero_decoded (d limit : ℕ) {I : Type} [Fintype I] (p : I) :
    atCode (encode d limit (fun _ : I ↦ 0)) p = 0 := by simp [atCode, encode, code_zero]

private theorem spare_target_sum (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) :
    (∑ p : Site g n, spareWeight o p * rawInput o x t j p) =
      ∑ p : OffsetSite, o.weight p * o.input (chooseOffset x t) j p := by
  have hc (s : Common) : spareWeight (g := g) (n := n) o (.inl s) * commonInput j s = 0 := by
    cases s <;> cases j <;> simp [spareWeight, commonInput]
  rw [site_sum]
  simp only [rawInput, hc, sum_const_zero, zero_add]
  simp only [spareWeight, zero_mul, sum_const_zero, zero_add, add_zero]

private theorem spare_estimate_sum (o : OffsetRow) (x : Source g) (t : Bool) (j : Column) :
    (∑ p : Site g n, decoded 7 65504 (spareWeight o p) * xDecoded j (rawInput o x t j p)) = 0 := by
  have hz : decoded 7 65504 0 = 0 := by simp [decoded, code_zero]
  have hc (s : Common) : decoded 7 65504 (spareWeight (g := g) (n := n) o (.inl s)) *
      xDecoded j (commonInput j s) = 0 := by
    cases s <;> cases j <;> simp [spareWeight, commonInput, hz]
  rw [site_sum]
  simp only [rawInput, hc, zero_add, sum_const_zero]
  simp only [spareWeight, hz, zero_mul, sum_const_zero, add_zero, o.decoded_zero]

private theorem spare_target (o : OffsetRow) (x : Source g) (t : Bool) (i : Fin g) (r : Fin 11)
    (j : Column) : (bank o g n).target x t i (.inr r) j =
      if special i r then (∑ p, o.weight p * o.input (chooseOffset x t) j p) else 0 := by
  by_cases h : special i r
  · simpa only [Bank.target, bank, h, ↓reduceIte] using spare_target_sum (n := n) o x t j
  · simp [Bank.target, bank, h]

private theorem spare_estimate (o : OffsetRow) (x : Source g) (on t : Bool) (i : Fin g) (r : Fin 11)
    (j : Column) : (bank o g n).estimate x on t i (.inr r) j = 0 := by
  by_cases h : special i r
  · simpa only [Bank.estimate, bank, h, ↓reduceIte, act_at, spare_field] using
      spare_estimate_sum (n := n) o x t j
  · simp [Bank.estimate, bank, h, zero_decoded]

theorem tile_cost (o : OffsetRow) (x : Source g) (on t : Bool) (i : Fin g) :
    (bank o g n).tileCost x on t i =
      tileActiveLoss on t (x.1.1 i).val (chooseWord x.1 t i) +
        (if i.val = 0 then offsetLoss (chooseOffset x t) else 0) := by
  rw [Bank.tileCost, Fintype.sum_sum_type]
  simp only [active_target, active_estimate, spare_target, spare_estimate, sub_zero]
  have hr (r : Fin 11) :
      (∑ j : Column, (if special i r then (∑ p, o.weight p * o.input (chooseOffset x t) j p) else 0)^2) =
        if special i r then offsetLoss (chooseOffset x t) else 0 := by
    by_cases h : special i r
    · simpa only [h, ↓reduceIte] using o.exact_loss (chooseOffset x t)
    · simp [h]
  simp only [hr]
  apply congrArg (fun y ↦ tileActiveLoss on t (x.1.1 i).val (chooseWord x.1 t i) + y)
  by_cases h : i.val = 0 <;> simp [special, h]

end CalibrationInformation.Necessary.Sparse
