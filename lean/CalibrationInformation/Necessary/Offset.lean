module

public import CalibrationInformation.Necessary.OffsetFields
public import Mathlib.NumberTheory.SumFourSquares
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Four high columns realize an independently chosen 1038-bit offset. Each
root is itself a 519-bit word. The public selection of four columns makes
their A8 codes identical for every representation and every offset. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

set_option exponentiation.threshold 1200

namespace OffsetFields

theorem four_roots (v : Offset) :
    ∃ f : Fin 4 → Root, (∑ j : Fin 4, (f j).val ^ 2) = v.val := by
  obtain ⟨a,b,c,d,hs⟩ := Nat.sum_four_squares v.val
  have limit (r : ℕ) (h : r^2 ≤ v.val) : r < 2^519 := by
    apply lt_of_not_ge
    intro hr
    have hl : (2^519)^2 ≤ r^2 := Nat.pow_le_pow_left hr 2
    exact (lt_of_le_of_lt (hl.trans h) v.isLt).false
  let f : Fin 4 → Root := ![⟨a, limit a (by omega)⟩, ⟨b, limit b (by omega)⟩,
    ⟨c, limit c (by omega)⟩, ⟨d, limit d (by omega)⟩]
  refine ⟨f, ?_⟩
  simp [f, Fin.sum_univ_succ, ← hs, Nat.add_assoc]

noncomputable def roots (v : Offset) : Fin 4 → Root := (four_roots v).choose

theorem roots_sum (v : Offset) : (∑ j : Fin 4, (roots v j).val ^ 2) = v.val :=
  (four_roots v).choose_spec

noncomputable def input (v : Offset) : Column → OffsetSite → ℚ
  | .inl _, _ => 0
  | .inr j, p => if h : j.val < 4 then rootInput (roots v ⟨j.val,h⟩) p else 0

def publicCode : Column → OffsetSite → ℤ
  | .inl _, _ => 0
  | .inr j, p => if j.val < 4 then rootCode p else 0

theorem input_is_bf (v : Offset) (j : Column) (p : OffsetSite) : BF16 (input v j p) := by
  cases j with
  | inl j => exact bf16_zero
  | inr j =>
    simp only [input]
    split <;> first | exact input_bf _ _ | exact bf16_zero

theorem input_encoded (v : Offset) (j : Column) (p : OffsetSite) :
    code 127 (halfValue (inputWord j)) (input v j p) = publicCode j p := by
  cases j with
  | inl j => exact code_zero ..
  | inr j =>
    by_cases h : j.val < 4 <;> simp only [input, publicCode, inputWord, half_cap, h,
      ↓reduceDIte, ↓reduceIte, code_zero, root_encoded]

theorem zero_product (v : Offset) (j : Column) :
    (∑ p : OffsetSite, decoded 7 65504 (weight p) * xDecoded j (input v j p)) = 0 := by
  cases j with
  | inl j => simp only [input, x_decoded_zero, mul_zero, sum_const_zero]
  | inr j =>
    by_cases h : j.val < 4
    · simpa only [input, xDecoded, inputWord, half_cap, h, ↓reduceDIte] using
        decoded_product (roots v ⟨j.val,h⟩)
    · simp only [input, h, ↓reduceDIte, x_decoded_zero, mul_zero, sum_const_zero]

theorem squared_offset (v : Offset) :
    (∑ j : Column, (∑ p : OffsetSite, weight p * input v j p)^2) = offsetLoss v := by
  let cost (j : Fin 18) := (∑ p : OffsetSite, weight p * input v (.inr j) p)^2
  have unused (j : Fin 14) : cost (Fin.natAdd 4 j) = 0 := by
    simp [cost, input]
  have used (j : Fin 4) : cost (Fin.castAdd 14 j) =
      ((2 : ℚ)^(-266 : ℤ))^2 * (roots v j).val^2 := by
    simp only [cost, input, Fin.val_castAdd, j.isLt, ↓reduceDIte, target, mul_pow]
  have low (j : Fin 14) : (∑ p : OffsetSite, weight p * input v (.inl j) p)^2 = 0 := by
    simp only [input, mul_zero, sum_const_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow]
  have hv : (∑ j : Fin 4, ((roots v j).val : ℚ)^2) = v.val := by exact_mod_cast roots_sum v
  rw [Fintype.sum_sum_type]
  simp only [low, sum_const_zero, zero_add]
  change ∑ j, cost j = _
  rw [Fin.sum_univ_add (a := 4) (b := 14) cost]
  simp only [used, unused, sum_const_zero, add_zero, ← mul_sum, hv]
  norm_num [offsetLoss]
  ring

end OffsetFields

noncomputable def offsetRow : OffsetRow where
  weight := OffsetFields.weight
  input := OffsetFields.input
  publicCode := OffsetFields.publicCode
  weight_bf := OffsetFields.weight_bf
  input_bf := OffsetFields.input_is_bf
  weight_bound := OffsetFields.weight_bound
  low_bound := fun _ _ _ ↦ by norm_num [OffsetFields.input, u]
  encoded := OffsetFields.input_encoded
  decoded_zero := OffsetFields.zero_product
  exact_loss := OffsetFields.squared_offset

end CalibrationInformation.Necessary
