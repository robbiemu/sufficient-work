module

public import CalibrationInformation.Normal.Bank.Layout
import Mathlib.Tactic.Ring

/-! Multiply the original and decoded matrices using the rational format
encoder. The integer tile formula equals the native Frobenius loss on
every consistent source, including the inactive spare rows. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

def originalProduct (y : RationalBatch) (i : Tile) (a : Position) (c : Col) : ℚ :=
  ∑ p, weight i a p * y c p

noncomputable def decodedProduct (seven : Bool) (y : RationalBatch) (i : Tile)
    (a : Position) (c : Col) : ℚ :=
  ∑ p, Necessary.atCode (Necessary.encode (divisor seven) 7 (weight i a)) p *
       Necessary.atCode (Necessary.encode 127 127 (y c)) p

theorem productValue_sum {I : Type*} [Fintype I] (f : I → ℤ) :
    (∑ j, productValue (f j)) = productValue (∑ j, f j) := by simp [productValue, div_eq_mul_inv, sum_mul]

theorem lossValue_sum {I : Type*} [Fintype I] (f : I → ℤ) :
    (∑ j, lossValue (f j)) = lossValue (∑ j, f j) := by simp [lossValue, div_eq_mul_inv, sum_mul]

theorem lossValue_mul (m : ℕ) (z : ℤ) : (m : ℚ)*lossValue z = lossValue (m*z) := by
  simp [lossValue]
  ring

def represented (x : Batch) : RationalBatch := fun c p ↦ scalar (x c p)

theorem original_product (x : Batch) (i : Tile) (a : Position) (c : Col) :
    originalProduct (represented x) i a c =
      if inactive i (rowKind a) then 0 else productValue (target x i (rowKind a) c) := by
  by_cases h : inactive i (rowKind a)
  · simp [originalProduct,weight,h]
  · simp only [originalProduct, weight, h, ↓reduceIte, represented, scalar_mul,
      productValue_sum, prototype, dot_extend, target, commonProduct, privateProduct]

private theorem zero_encoded (seven : Bool) : Necessary.encode (divisor seven) 7 (fun _ : Addr ↦ 0) =
    ⟨15360, fun _ ↦ 0⟩ := by
  have hpeak : Necessary.peak (fun _ : Addr ↦ 0) = 0 :=
    Necessary.peak_eq _ 0 (fun _ ↦ by simp) 0 (by simp)
  apply Necessary.Encoded.ext
  · simp [Necessary.encode, hpeak, Necessary.scaleWord]
  · funext p
    simp [Necessary.encode, Necessary.code_zero]

theorem weight_fields (seven : Bool) (i : Tile) (a : Position) :
    Necessary.encode (divisor seven) 7 (weight i a) =
      if inactive i (rowKind a) then ⟨15360, fun _ ↦ 0⟩
      else ⟨wWord seven (rowKind a), wLetters seven i (rowKind a)⟩ := by
  by_cases h : inactive i (rowKind a)
  · have hw : weight i a = fun _ ↦ 0 := funext fun p ↦ ite_eq_left h
    rw [hw, ite_eq_left h]
    exact zero_encoded seven
  · have hw : weight i a = fun p ↦ scalar (prototype i (rowKind a) p) := funext fun p ↦ ite_eq_right h
    rw [hw, ite_eq_right h]
    exact prototype_encoded seven i (rowKind a)

theorem letters_dot (seven t : Bool) (i : Tile) (r : Row) (c : Col) :
    (∑ p, wLetters seven i r p * aCode t c p) = codeDot seven r c := by
  simp [wLetters, dot_extend, code_dot]

theorem decoded_product (seven t : Bool) {x : Batch} (h : Consistent t x)
    (i : Tile) (a : Position) (c : Col) : decodedProduct seven (represented x) i a c =
      if inactive i (rowKind a) then 0 else productValue (q seven t (rowKind a) c) := by
  have hd := letters_dot seven t i (rowKind a) c
  unfold decodedProduct
  rw [weight_fields]
  change (∑ p, _ * Necessary.atCode (Necessary.encode 127 127 (fun j ↦ scalar (x c j))) p) = _
  rw [h.2 c]
  by_cases ha : inactive i (rowKind a)
  · simp [ha,Necessary.atCode]
  · simp only [ha, ↓reduceIte, Necessary.atCode, aFields, wHalfValue, aHalfValue]
    calc
      _ = scalar (wScale seven (rowKind a)) * scalar (aScale c) *
          ∑ p, ((wLetters seven i (rowKind a) p * aCode t c p : ℤ) : ℚ) := by
        rw [mul_sum]
        apply sum_congr rfl
        intro p _
        push_cast
        ring
      _ = _ := by
        rw [← Int.cast_sum, hd, scalar_mul]
        simp [q, productValue]
        ring

/-- Put the 64 rows of a tile back into the physical sum of squared errors. -/
theorem physical_tile_loss (seven t : Bool) {x : Batch} (h : Consistent t x) (i : Tile) :
    (∑ a, ∑ c, (originalProduct (represented x) i a c -
      decodedProduct seven (represented x) i a c)^2) = lossValue (tileLoss seven t x i) := by
  let byRow (r : Row) : ℤ := ∑ c, (target x i r c - q seven t r c)^2
  have hr (a : Position) : (∑ c, (originalProduct (represented x) i a c -
      decodedProduct seven (represented x) i a c)^2) =
      if inactive i (rowKind a) then 0 else lossValue (byRow (rowKind a)) := by
    by_cases ha : inactive i (rowKind a)
    · simp [original_product, decoded_product seven t h, ha]
    · simp only [original_product, decoded_product seven t h, ha, ↓reduceIte, product_square,
        lossValue_sum, byRow]
  rw [sum_congr rfl (fun a _ ↦ hr a), sum_rowKinds (fun r ↦ if inactive i r then 0 else lossValue (byRow r))]
  unfold tileLoss
  rw [← lossValue_sum]
  apply sum_congr rfl
  intro r _
  by_cases ha : inactive i r
  · simp [ha, rowCopies, show r.val = 13 ∧ i ≠ 0 from ha, lossValue]
  · simpa only [ha, ↓reduceIte, rowCopies, show ¬(r.val = 13 ∧ i ≠ 0) from ha] using
      lossValue_mul (copies r) (byRow r)

def maskLoss (t : Bool) (x : Batch) (s : Finset Tile) : ℤ :=
  ∑ i, if i ∈ s then tileLoss true t x i else tileLoss false t x i

noncomputable def frobeniusLoss (y : RationalBatch) (s : Finset Tile) : ℚ :=
  ∑ r : Fin 4864, let i := (globalRow.symm r).1
                  let a := (globalRow.symm r).2
                  ∑ c, (originalProduct y i a c - decodedProduct (decide (i ∈ s)) y i a c)^2

theorem physical_loss (t : Bool) {x : Batch} (h : Consistent t x) (s : Finset Tile) :
    frobeniusLoss (represented x) s = lossValue (maskLoss t x s) := by
  unfold frobeniusLoss
  rw [← globalRow.sum_comp]
  simp only [Equiv.symm_apply_apply, Fintype.sum_prod_type]
  unfold maskLoss
  rw [← lossValue_sum]
  apply sum_congr rfl
  intro i _
  by_cases hi : i ∈ s
  · simpa [hi] using physical_tile_loss true t h i
  · simpa [hi] using physical_tile_loss false t h i

end CalibrationInformation.Normal
