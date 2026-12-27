module

public import CalibrationInformation.Normal.Lower.IntervalSpec

/-! At fixed gains, the change of the baseline using /8 throughout equals the change of
squared products centered at the decoded midpoints. All quantities named
`center` use physical product units. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def center (t : Bool) (x : Batch) (i : Tile) (r : Row) (c : Col) : ℚ :=
  ((target x i r c : ℚ) - ((q true t r c : ℚ)+(q false t r c : ℚ))/2) / 2^44

def aggregate (f : Tile → Row → Col → ℚ) : ℚ :=
  ∑ i, ∑ r, (rowCopies i r : ℚ) * ∑ c, f i r c

def physicalCenter (t : Bool) (x : Batch) : ℚ := aggregate fun i r c ↦ (center t x i r c)^2

def integralSquare (seven t : Bool) (x : Batch) (i : Tile) (r : Row) (c : Col) : ℚ :=
  ((target x i r c - q seven t r c : ℤ) : ℚ)^2

private theorem aggregate_loss (seven t : Bool) (x : Batch) :
    aggregate (integralSquare seven t x) = ((∑ i, tileLoss seven t x i : ℤ) : ℚ) := by
  simp only [aggregate, integralSquare, tileLoss, Int.cast_sum, Int.cast_mul,Int.cast_natCast,
    Int.cast_pow]

private theorem aggregate_add (f g : Tile → Row → Col → ℚ) :
    aggregate (fun i r c ↦ f i r c + g i r c) = aggregate f + aggregate g := by
  simp only [aggregate,sum_add_distrib,mul_add]

private theorem aggregate_sub (f g : Tile → Row → Col → ℚ) :
    aggregate (fun i r c ↦ f i r c - g i r c) = aggregate f - aggregate g := by
  simp only [aggregate,sum_sub_distrib,mul_sub]

private theorem aggregate_scale (k : ℚ) (f : Tile → Row → Col → ℚ) :
    aggregate (fun i r c ↦ k*f i r c) = k*aggregate f := by
  simp only [aggregate,mul_sum]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro r _
  exact sum_congr rfl (fun c _ ↦ by ring)

theorem baseline_difference (t : Bool) (x y : Batch) (hg : ∀ i, gain t x i = gain t y i) :
    ((baseline t y - baseline t x : ℤ) : ℚ) / 2^88 = physicalCenter t y - physicalCenter t x := by
  have per (i : Tile) (r : Row) (c : Col) :
      integralSquare false t y i r c + integralSquare true t y i r c -
      (integralSquare false t x i r c + integralSquare true t x i r c) =
      2*2^88*((center t y i r c)^2-(center t x i r c)^2) := by
    unfold integralSquare center
    push_cast
    ring
  have all := congrArg aggregate (funext fun i ↦ funext fun r ↦ funext fun c ↦ per i r c)
  rw [aggregate_sub,aggregate_add,aggregate_add,aggregate_scale,aggregate_sub] at all
  simp only [aggregate_loss] at all
  have same : (∑ i, gain t x i) = ∑ i, gain t y i := sum_congr rfl (fun i _ ↦ hg i)
  simp only [gain,sum_sub_distrib] at same
  have rat := congrArg (fun z : ℤ ↦ (z:ℚ)) same
  simp only [Int.cast_sub] at rat
  change _ = 2*2^88*(physicalCenter t y-physicalCenter t x) at all
  unfold baseline
  push_cast only [Int.cast_sub]
  linarith

abbrev RegularRow := Fin 2

def lowRow (r : Lane) : Row := r.castAdd 3
def highRow (h : RegularRow) : Row := ⟨11+h.val,by omega⟩
def weight (h : RegularRow) : ℕ := if h=0 then 48 else 4

theorem copies_low : ∀ i r, rowCopies i (lowRow r) = 1 := by decide +kernel
theorem copies_high : ∀ i h, rowCopies i (highRow h) = weight h := by decide +kernel
theorem copies_special : ∀ i, rowCopies i 13 = if i=0 then 1 else 0 := by decide +kernel

theorem sum_rows {α : Type*} [AddCommMonoid α] (f : Row → α) :
    (∑ r, f r) = (∑ r, f (lowRow r)) + (∑ h, f (highRow h)) + f 13 := by
  rw [Fin.sum_univ_add (a := 11) (b := 3),Fin.sum_univ_three,Fin.sum_univ_two]
  change _ = (∑ r : Lane, f (r.castAdd 3))+(f 11+f 12)+f 13
  simp [add_assoc]

def lowSquares (t : Bool) (x : Batch) : ℚ :=
  ∑ i, ∑ l, ∑ c, (center t x i (lowRow l) c)^2

def regularEarly (t : Bool) (x : Batch) : ℚ :=
  ∑ i, ∑ h, (weight h : ℚ) * ∑ j, (center t x i (highRow h) (earlyCol j))^2

def regularHigh (t : Bool) (x : Batch) : ℚ :=
  ∑ i, ∑ h, (weight h : ℚ) * ∑ j, (center t x i (highRow h) (highCol j))^2

def offsetSquares (t : Bool) (x : Batch) : ℚ := ∑ c, (center t x 0 13 c)^2

theorem physicalCenter_split (t : Bool) (x : Batch) :
    physicalCenter t x = lowSquares t x + regularEarly t x + regularHigh t x + offsetSquares t x := by
  unfold physicalCenter aggregate
  simp_rw [sum_rows,copies_low,copies_high,copies_special]
  norm_num only [Nat.cast_one,one_mul, Nat.cast_ite,Nat.cast_zero,ite_mul,zero_mul,sum_add_distrib]
  simp only [sum_ite_eq',mem_univ,↓reduceIte]
  have split (i : Tile) (h : RegularRow) := sum_cols (fun c ↦ (center t x i (highRow h) c)^2)
  simp_rw [split,mul_add,sum_add_distrib]
  unfold lowSquares regularEarly regularHigh offsetSquares
  ring

end CalibrationInformation.Normal.Lower
