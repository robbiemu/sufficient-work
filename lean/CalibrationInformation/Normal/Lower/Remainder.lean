module

public import CalibrationInformation.Normal.Lower.LowResidual
public import CalibrationInformation.Normal.Lower.Residuals
public import CalibrationInformation.Normal.Lower.Words

/-! The remaining squares at an unadjusted interval origin. The repeated
rows' early-column squares are nonnegative and cost their full possible
range once in a difference. The fixed reference of the offset row removes
its large common square. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

structure Origin where
  digits : LowDigits
  fields : HighFields
  common : HighCol → Shared
  validFields : ∀ i j k, |fields i j k| ≤ 256
  validCommon : ∀ j, (common j).Valid j

def Origin.batch (z : Origin) (t : Bool) : Batch := source t z.digits z.fields z.common earlyZero
def Origin.shared (z : Origin) : Vector := fun j ↦ displacement (z.common j) j

noncomputable def chosenOrigin (w : Word) {v : Vector} {u : HighCol → Shared}
    (hu : Rounded w.1 v u) (o : Order) : Origin where
  digits i := (selections o w u i).low
  fields i j k := (selections o w u i).signed (j,k)
  common := u
  validFields i j k := (selections o w u i).bounded (j,k)
  validCommon := hu.valid

theorem sq_bounded {x b : ℚ} (h : |x| ≤ b) : x^2 ≤ b^2 :=
  (sq_abs x).symm.le.trans (pow_le_pow_left₀ (abs_nonneg _) h _)

def earlyAllowance : ℚ := 12*(7/4096)^2+(7/32)^2
def specialAllowance : ℚ := (3/10)*(64+3/10)
def baseReference : ℚ := ∑ j, (offsetBase j)^2

def remainder (t : Bool) (z : Origin) : ℚ :=
  lowSquares t (z.batch t) + regularEarly t (z.batch t) + offsetSquares t (z.batch t)

theorem low_interval (t : Bool) (z : Origin) :
    0 ≤ lowSquares t (z.batch t) ∧ lowSquares t (z.batch t) ≤ 76*11*32/16 := by
  unfold lowSquares
  constructor
  · exact sum_nonneg (fun i _ ↦ sum_nonneg (fun l _ ↦ sum_nonneg (fun c _ ↦ sq_nonneg _)))
  · calc
      _ ≤ ∑ _i : Tile, ∑ _l : Lane, ∑ _c : Col, ((1/4:ℚ)^2) := by
        apply sum_le_sum
        intro i _
        apply sum_le_sum
        intro l _
        apply sum_le_sum
        intro c _
        exact sq_bounded (low_center_bound t _ _ _ _ z.validCommon z.validFields i l c)
      _ = _ := by norm_num

theorem early_interval (t : Bool) (z : Origin) :
    0 ≤ regularEarly t (z.batch t) ∧ regularEarly t (z.batch t) ≤ 76*52*earlyAllowance := by
  unfold regularEarly
  constructor
  · exact sum_nonneg (fun i _ ↦ sum_nonneg (fun h _ ↦ mul_nonneg (Nat.cast_nonneg _) (sum_nonneg (fun j _ ↦ sq_nonneg _))))
  · have hm : (∑ j, (earlyBound j)^2) = earlyAllowance := by decide +kernel
    calc
      _ ≤ ∑ _i : Tile, ∑ h, (weight h : ℚ)*∑ j, (earlyBound j)^2 := by
        apply sum_le_sum
        intro i _
        apply sum_le_sum
        intro h _
        apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg _)
        exact sum_le_sum (fun j _ ↦ sq_bounded (early_regular_bound t _ _ _ i h j))
      _ = _ := by rw [hm,←sum_mul,weight_sum]; simp; ring

theorem offset_interval (t : Bool) (z : Origin) :
    |offsetSquares t (z.batch t) - baseReference| ≤ 19*specialAllowance := by
  have one (j : HighCol) : |(center t (z.batch t) 0 13 (highCol j))^2 - (offsetBase j)^2| ≤
      specialAllowance := by
    let a := center t (z.batch t) 0 13 (highCol j)
    let b := offsetBase j
    have h : |a-b| ≤ 3/10 := offset_deviation t _ _ _ _ 0 j (z.validCommon j)
    have hb := offsetBase_bound j
    change |b| ≤ 32 at hb
    change |a^2-b^2| ≤ _
    rw [show a^2-b^2 = (a-b)*(2*b+(a-b)) by ring, abs_mul]
    apply mul_le_mul h _ (abs_nonneg _) (by norm_num : (0:ℚ) ≤ 3/10)
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_of_pos (by norm_num : (0:ℚ)<2)]
    linarith
  unfold offsetSquares baseReference
  rw [sum_cols]
  simp only [Origin.batch, early_offset_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, sum_const_zero, zero_add]
  rw [←sum_sub_distrib]
  calc
    _ ≤ ∑ j, |(center t (z.batch t) 0 13 (highCol j))^2-(offsetBase j)^2| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ _ : HighCol, specialAllowance := sum_le_sum (fun j _ ↦ one j)
    _ = _ := by simp

/-- Both corrections are included in this exact physical allowance, in units
of loss per repeated row. -/
theorem remainder_difference (t : Bool) (x y : Origin) :
    |remainder t y-remainder t x| ≤ (52*76)*(894831263/1363148800) := by
  obtain ⟨lx,ux⟩ := low_interval t x
  obtain ⟨ly,uy⟩ := low_interval t y
  obtain ⟨ex,vx⟩ := early_interval t x
  obtain ⟨ey,vy⟩ := early_interval t y
  obtain ⟨sx,tx⟩ := abs_le.mp (offset_interval t x)
  obtain ⟨sy,ty⟩ := abs_le.mp (offset_interval t y)
  unfold remainder
  norm_num [earlyAllowance,specialAllowance] at vx vy sx tx sy ty ⊢
  rw [abs_le]
  constructor <;> linarith

end CalibrationInformation.Normal.Lower
