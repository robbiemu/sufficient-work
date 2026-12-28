module

public import CalibrationInformation.Normal.Lower.Expansion

/-! Bounds for the common quadratic and its cross term with the private
inputs. The 150-unit slope holds through the entire box, including the
possible slack displacement in column 15. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def distance (v w : Vector) : ℚ := ∑ j, |v j-w j|

theorem distance_comm (v w : Vector) : distance v w = distance w v := by
  unfold distance
  exact sum_congr rfl (fun j _ ↦ abs_sub_comm _ _)

theorem distance_triangle (v w z : Vector) : distance v z ≤ distance v w + distance w z := by
  unfold distance
  rw [←sum_add_distrib]
  exact sum_le_sum (fun j _ ↦ abs_sub_le _ _ _)

theorem privateMean_bound (z : Origin) (i : Tile) (j : HighCol) :
    |privateMean z.fields i j| ≤ 27/64 := by
  unfold privateMean
  rw [abs_div,abs_of_pos (by norm_num : (0:ℚ) < 52*4096),div_le_iff₀ (by norm_num : (0:ℚ)<52*4096)]
  calc
    _ ≤ ∑ k, |(fieldWeight k : ℚ)*(z.fields i j k : ℚ)| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ k, (fieldWeight k : ℚ)*256 := by
      apply sum_le_sum
      intro k _
      rw [abs_mul,abs_of_nonneg (Nat.cast_nonneg _)]
      exact mul_le_mul_of_nonneg_left (by exact_mod_cast z.validFields i j k) (Nat.cast_nonneg _)
    _ ≤ _ := by decide +kernel

theorem abs_dot (c p : Vector) {b : ℚ} (hp : ∀ j, |p j| ≤ b) :
    |dot c p| ≤ b * ∑ j, |c j| := by
  apply (abs_sum_le_sum_abs _ _).trans
  rw [mul_sum]
  apply sum_le_sum
  intro j _
  rw [abs_mul,mul_comm b]
  exact mul_le_mul_of_nonneg_left (hp j) (abs_nonneg _)

def mixedAt (v p : Vector) : ℚ := quadratic v + dot (linear v) p
def mixed (v : Vector) (z : Origin) : ℚ := quadratic v + linearEval (linear v) z

theorem mixed_mean (v : Vector) (z : Origin) :
    mixed v z = tileMean (fun i ↦ mixedAt v (privateMean z.fields i)) := by
  unfold mixed mixedAt linearEval
  rw [tileMean_add,tileMean_const]

theorem mixedAt_lipschitz (v w p : Vector)
    (hv : ∀ j, |v j| ≤ actualLimit j) (hw : ∀ j, |w j| ≤ actualLimit j)
    (hp : ∀ j, |p j| ≤ 27/64) :
    |mixedAt v p-mixedAt w p| ≤ 150*distance v w := by
  have slope (j : HighCol) : |v j+w j+2*bias j+2*p j| ≤ 150 := by
    have lim : ∀ j, 2*(actualLimit j + |bias j| + 27/64) ≤ 150 := by decide +kernel
    have hb := abs_le.mp (le_refl |bias j|)
    obtain ⟨a,b⟩ := abs_le.mp (hv j)
    obtain ⟨c,d⟩ := abs_le.mp (hw j)
    obtain ⟨e,f⟩ := abs_le.mp (hp j)
    apply abs_le.mpr
    constructor <;> linarith [lim j,hb.1,hb.2]
  have eq : mixedAt v p - mixedAt w p =
      ∑ j, (v j-w j)*(v j+w j+2*bias j+2*p j) := by
    unfold mixedAt quadratic dot linear
    simp_rw [←sum_add_distrib,←sum_sub_distrib]
    exact sum_congr rfl (fun j _ ↦ by ring)
  rw [eq]
  apply (abs_sum_le_sum_abs _ _).trans
  unfold distance
  rw [mul_sum]
  apply sum_le_sum
  intro j _
  rw [abs_mul, mul_comm (150:ℚ)]
  exact mul_le_mul_of_nonneg_left (slope j) (abs_nonneg _)

theorem quadratic_lipschitz (v w : Vector) (hv : ∀ j, |v j| ≤ actualLimit j)
    (hw : ∀ j, |w j| ≤ actualLimit j) : |quadratic v - quadratic w| ≤ 150*distance v w := by
  simpa [mixedAt,dot] using mixedAt_lipschitz v w (fun _ ↦ 0) hv hw (by norm_num)

theorem mixed_lipschitz (v w : Vector) (z : Origin) (hv : ∀ j, |v j| ≤ actualLimit j)
    (hw : ∀ j, |w j| ≤ actualLimit j) : |mixed v z - mixed w z| ≤ 150*distance v w := by
  rw [mixed_mean,mixed_mean,←tileMean_sub]
  exact abs_tileMean _ _ (fun i ↦ mixedAt_lipschitz v w _ hv hw (privateMean_bound z i))

theorem shared_bound (z : Origin) (j : HighCol) : |z.shared j| ≤ actualLimit j :=
  displacement_bound _ _ (z.validCommon j)

theorem rounded_distance {s : Shift} {v : Vector} {u : HighCol → Shared} (hu : Rounded s v u) :
    distance (fun j ↦ displacement (u j) j) v ≤ ∑ j, coordError j :=
  sum_le_sum (fun j _ ↦ hu.coord j)

theorem mixed_rounding {s : Shift} (z : Origin) {v : Vector} (hv : Fits (shiftValue s) v)
    (hu : Rounded s v z.common) : |mixed z.shared z-mixed v z| ≤ 2 := by
  have L := mixed_lipschitz z.shared v z (shared_bound _) (fun j ↦ (hv.2 j).trans (limit_le_actual j))
  have D : distance z.shared v ≤ ∑ j, coordError j := rounded_distance hu
  have C : 150*(∑ j, coordError j) ≤ 2 := by decide +kernel
  linarith

end CalibrationInformation.Normal.Lower
