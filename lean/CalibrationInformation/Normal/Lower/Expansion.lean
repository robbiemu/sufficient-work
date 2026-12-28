module

public import CalibrationInformation.Normal.Lower.Remainder

/-! Split the dominant repeated-row contribution into the common quadratic,
the private linear term and the bounded sum of private squares. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def tileMean (f : Tile → ℚ) : ℚ := (∑ i, f i)/76

theorem tileMean_sub (f g : Tile → ℚ) :
    tileMean (fun i ↦ f i - g i) = tileMean f - tileMean g := by
  simp only [tileMean,sum_sub_distrib,sub_div]

theorem tileMean_add (f g : Tile → ℚ) :
    tileMean (fun i ↦ f i + g i) = tileMean f + tileMean g := by
  simp only [tileMean,sum_add_distrib,add_div]

theorem tileMean_mul (a : ℚ) (f : Tile → ℚ) :
    tileMean (fun i ↦ a*f i) = a*tileMean f := by
  simp only [tileMean,←mul_sum]
  ring

theorem tileMean_const (a : ℚ) : tileMean (fun _ ↦ a) = a := by simp [tileMean]

theorem abs_tileMean (f : Tile → ℚ) (b : ℚ) (h : ∀ i, |f i| ≤ b) : |tileMean f| ≤ b := by
  rw [tileMean,abs_div,abs_of_pos (by norm_num : (0:ℚ)<76),div_le_iff₀ (by norm_num : (0:ℚ)<76)]
  calc
    _ ≤ ∑ i, |f i| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i : Tile, b := sum_le_sum (fun i _ ↦ h i)
    _ = _ := by simp [mul_comm]

def linearEval (c : Vector) (z : Origin) : ℚ := tileMean (fun i ↦ dot c (privateMean z.fields i))
def regularSum (f : Tile → RegularRow → HighCol → ℚ) : ℚ :=
  ∑ i, ∑ h, (weight h : ℚ)*∑ j, f i h j

def privateSquares (z : Origin) : ℚ := regularSum (fun i h j ↦ (rowPrivate z.fields i h j)^2)/(52*76)

private theorem regularSum_add (f g : Tile → RegularRow → HighCol → ℚ) :
    regularSum (fun i h j ↦ f i h j + g i h j) = regularSum f + regularSum g := by
  simp [regularSum,sum_add_distrib,mul_add]

private theorem regularSum_common (v : Vector) :
    regularSum (fun _ _ j ↦ v j) = (52*76)*(∑ j, v j) := by
  change (∑ _i : Tile, ∑ h, (weight h : ℚ)*(∑ j, v j)) = _
  rw [←sum_mul,weight_sum]
  simp; ring

private theorem regularSum_linear (c : Vector) (z : Origin) :
    regularSum (fun i h j ↦ c j*rowPrivate z.fields i h j) = (52*76)*linearEval c z := by
  have one (i : Tile) : (∑ h, (weight h : ℚ)*(∑ j, c j*rowPrivate z.fields i h j)) =
      52*dot c (privateMean z.fields i) := by
    unfold dot
    simp_rw [mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro j _
    calc
      _ = c j*∑ h, (weight h : ℚ)*rowPrivate z.fields i h j := by
        rw [mul_sum]; exact sum_congr rfl (fun h _ ↦ by ring)
      _ = _ := by rw [rowPrivate_mean]; ring
  unfold regularSum linearEval tileMean
  simp_rw [one,←mul_sum]
  ring

theorem regular_expansion (t : Bool) (z : Origin) :
    regularHigh t (z.batch t) = (52*76)*((∑ j, (bias j)^2) + quadratic z.shared +
      linearEval (linear z.shared) z + privateSquares z) := by
  have hs : (sign t : ℚ)^2 = 1 := by exact_mod_cast sign_sq t
  have entry (i : Tile) (h : RegularRow) (j : HighCol) :
      (center t (z.batch t) i (highRow h) (highCol j))^2 =
      ((bias j)^2 + ((z.shared j)^2+2*bias j*z.shared j)) +
      linear z.shared j * rowPrivate z.fields i h j + (rowPrivate z.fields i h j)^2 := by
    rw [Origin.batch,regular_center t _ _ _ _ _ _ _ (z.validCommon j),mul_pow,hs,one_mul]
    unfold Origin.shared linear
    ring
  change regularSum _ = _
  have eq := congrArg regularSum (funext fun i ↦ funext fun h ↦ funext fun j ↦ entry i h j)
  change regularSum _ = _ at eq
  rw [eq, regularSum_add,regularSum_add,regularSum_linear,regularSum_common,sum_add_distrib]
  unfold quadratic privateSquares
  ring

theorem squares_interval (z : Origin) : 0 ≤ privateSquares z ∧ privateSquares z ≤ 19*(27/64)^2 := by
  have nn : 0 ≤ regularSum (fun i h j ↦ (rowPrivate z.fields i h j)^2) :=
    sum_nonneg (fun i _ ↦ sum_nonneg (fun h _ ↦ mul_nonneg (Nat.cast_nonneg _)
      (sum_nonneg (fun j _ ↦ sq_nonneg _))))
  constructor
  · exact div_nonneg nn (by norm_num)
  · apply (div_le_iff₀ (by norm_num : (0:ℚ) < 52*76)).mpr
    calc
      _ ≤ regularSum (fun _ _ _ ↦ (27/64 : ℚ)^2) := by
        apply sum_le_sum
        intro i _
        apply sum_le_sum
        intro h _
        apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg _)
        exact sum_le_sum (fun j _ ↦ sq_bounded (rowPrivate_bound z.fields z.validFields i h j))
      _ = _ := by rw [regularSum_common]; norm_num

def energy (t : Bool) (z : Origin) : ℚ :=
  quadratic z.shared + linearEval (linear z.shared) z + privateSquares z + remainder t z/(52*76)

theorem baseline_energy (t : Bool) (x y : Origin) (hg : ∀ i, gain t (x.batch t) i = gain t (y.batch t) i) :
    ((baseline t (y.batch t) - baseline t (x.batch t) : ℤ) : ℚ) =
      ((52*76)*2^88)*(energy t y-energy t x) := by
  have e := baseline_difference t _ _ hg
  rw [physicalCenter_split,physicalCenter_split,regular_expansion,regular_expansion] at e
  unfold energy remainder
  linarith

end CalibrationInformation.Normal.Lower
