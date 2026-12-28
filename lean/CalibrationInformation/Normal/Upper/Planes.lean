module

public import CalibrationInformation.Normal.Upper.Constants
public import CalibrationInformation.Normal.Upper.Rectangle
import Mathlib.Tactic.Ring

/-! The row rectangles use the true common and private products. Summing the
two sides with the physical multiplicities bounds the entire baseline and
its common and private affine corrections. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

def box (t : Bool) (r : Row) (c : Col) : Rectangle :=
  ⟨commonBound false t c (wCommon r), commonBound true t c (wCommon r),
   privateBound false c (wPrivate r), privateBound true c (wPrivate r),
   q true t r c, q false t r c⟩

def multiplicity (r : Row) : ℤ := if r.val = 13 then 1 else 76 * (copies r : ℤ)

private theorem multiplicity_eq : ∀ r, (∑ k, (rowCopies k r : ℤ)) = multiplicity r := by
  decide +kernel

def rowLimit (upper : Bool) (b : Rectangle) (i j : ℤ) : ℤ :=
  let v := rowRange b i j
  if upper then v.2 else v.1

def plane (upper t : Bool) (i j : ℤ) : ℤ :=
  ∑ r, multiplicity r * ∑ c, rowLimit upper (box t r c) i j

private theorem row_private (t : Bool) (x : Batch) (k : Tile) :
    (∑ r, (rowCopies k r : ℤ) * ∑ c, 2*diff t r c*privateProduct x k r c) =
      privateGain t x k := by
  have h : (∑ c, 2*diff t 13 c*privateProduct x k 13 c) = 0 := by
    simp [diff,offset_decoded_zero]
  simp_rw [rowCopies_mul k _ (fun r ↦ ∑ c, 2*diff t r c*privateProduct x k r c) h]
  unfold privateGain privateProduct privateCoeff
  simp only [mul_sum, sum_mul]
  rw [sum_comm]
  apply sum_congr rfl
  intro c _
  rw [sum_comm]
  apply sum_congr rfl
  intro f _
  apply sum_congr rfl
  intro r _
  ring

private theorem row_sum (t : Bool) (x : Batch) (k : Tile) (i j : ℤ) :
    (∑ r, (rowCopies k r : ℤ) * ∑ c,
      rowForm (box t r c) i j (commonProduct x r c) (privateProduct x k r c)) =
      1024 * tileLoss true t x k + 32*(i*gain t x k+(j-i)*privateGain t x k) := by
  rw [← row_private, gain_expansion]
  unfold rowForm Rectangle.delta Rectangle.known tileLoss
  simp only [box, target, diff, mul_sum, sum_add_distrib, mul_add]
  simp only [← sum_add_distrib]
  apply sum_congr rfl
  intro r _
  apply sum_congr rfl
  intro c _
  ring

private theorem total_limit (t : Bool) (i j : ℤ) (upper : Bool) :
    (∑ k, ∑ r, (rowCopies k r : ℤ) * ∑ c, rowLimit upper (box t r c) i j) =
      plane upper t i j := by
  rw [sum_comm]
  apply sum_congr rfl
  intro r _
  rw [← sum_mul, multiplicity_eq]

theorem plane_bounds {t : Bool} {x : Batch} (hx : Consistent t x) (i j : ℤ) :
    Inside (1024*(snapshot t x).1+
      32*(i*(∑ k, gain t x k)+(j-i)*(∑ k, privateGain t x k)))
      (plane false t i j, plane true t i j) := by
  let val (k : Tile) (r : Row) (c : Col) :=
    rowForm (box t r c) i j (commonProduct x r c) (privateProduct x k r c)
  have rr (k : Tile) (r : Row) (c : Col) :
      rowLimit false (box t r c) i j ≤ val k r c ∧ val k r c ≤ rowLimit true (box t r c) i j :=
    rectangle_bound _ _ _ _ _ (common_bounds hx c (wCommon r) (wCommon_block r))
      (private_bounds hx k c (wPrivate r))
  have sums (k : Tile) :
      (∑ r, (rowCopies k r : ℤ) * ∑ c, rowLimit false (box t r c) i j) ≤
        (∑ r, (rowCopies k r : ℤ) * ∑ c, val k r c) ∧
      (∑ r, (rowCopies k r : ℤ) * ∑ c, val k r c) ≤
        (∑ r, (rowCopies k r : ℤ) * ∑ c, rowLimit true (box t r c) i j) := by
    constructor
    · exact sum_le_sum (fun r _ ↦ mul_le_mul_of_nonneg_left (sum_le_sum fun c _ ↦ (rr k r c).1)
        (Int.natCast_nonneg _))
    · exact sum_le_sum (fun r _ ↦ mul_le_mul_of_nonneg_left (sum_le_sum fun c _ ↦ (rr k r c).2)
        (Int.natCast_nonneg _))
  unfold Inside
  change plane false t i j ≤ _ ∧ _ ≤ plane true t i j
  rw [← total_limit, ← total_limit]
  have eqn : (∑ k, ∑ r, (rowCopies k r : ℤ)*∑ c, val k r c) =
      1024*(snapshot t x).1 + 32*(i*(∑ k, gain t x k)+(j-i)*(∑ k, privateGain t x k)) := by
    dsimp only [val]
    simp_rw [row_sum]
    simp only [snapshot,mul_sum,sum_add_distrib,mul_add]
  rw [← eqn]
  exact ⟨sum_le_sum (fun k _ ↦ (sums k).1), sum_le_sum (fun k _ ↦ (sums k).2)⟩

end CalibrationInformation.Normal.Upper
