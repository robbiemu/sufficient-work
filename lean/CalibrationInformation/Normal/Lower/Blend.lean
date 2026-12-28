module

public import CalibrationInformation.Normal.Lower.Jumps

/-! The 512 equal interpolation steps stay inside the ideal box. Rounding
the two ends of a step still leaves total displacement below one. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def blend (lo hi : Vector) (k : Fin 513) : Vector :=
  fun j ↦ lo j + (k.val : ℚ)/512*(hi j-lo j)

@[simp] theorem blend_zero (lo hi : Vector) : blend lo hi 0 = lo := by
  funext j
  simp [blend]

@[simp] theorem blend_last (lo hi : Vector) : blend lo hi 512 = hi := by
  funext j
  norm_num [blend]

theorem blend_fits {x : ℚ} {lo hi : Vector} (fl : Fits x lo) (fh : Fits x hi) (k : Fin 513) :
    Fits x (blend lo hi k) := by
  let q := (k.val : ℚ)/512
  have a0 : 0 ≤ q := by dsimp [q]; positivity
  have a1 : 0 ≤ 1-q := by
    have hk : (k.val : ℚ) ≤ 512 := by exact_mod_cast (show k.val ≤ 512 from Nat.le_of_lt_succ k.isLt)
    dsimp [q]; linarith
  have ev (j : HighCol) : blend lo hi k j = (1-q)*lo j + q*hi j := by dsimp [blend,q]; ring
  constructor
  · have weighted : dot a (blend lo hi k) = (1-q)*dot a lo+q*dot a hi := by
      unfold dot
      simp_rw [ev]
      rw [mul_sum,mul_sum,←sum_add_distrib]
      exact sum_congr rfl (fun j _ ↦ by ring)
    rw [weighted,fl.1,fh.1]
    ring
  · intro j
    rw [ev]
    apply (abs_add_le _ _).trans
    rw [abs_mul,abs_mul,abs_of_nonneg a0,abs_of_nonneg a1]
    calc
      _ ≤ (1-q)*limit j+q*limit j := add_le_add
        (mul_le_mul_of_nonneg_left (fl.2 j) a1) (mul_le_mul_of_nonneg_left (fh.2 j) a0)
      _ = _ := by ring

theorem blend_step {x : ℚ} {lo hi : Vector} (fl : Fits x lo) (fh : Fits x hi) (k : Fin 512) :
    distance (blend lo hi k.succ) (blend lo hi (k.castAdd 1)) ≤ ∑ j, (2*limit j)/512 := by
  apply sum_le_sum
  intro j _
  have e : blend lo hi k.succ j - blend lo hi (k.castAdd 1) j = (hi j-lo j)/512 := by
    simp [blend,Fin.val_succ]
    ring
  rw [e, abs_div, abs_of_pos (by norm_num : (0:ℚ)<512)]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  exact (abs_sub _ _).trans (by linarith [fl.2 j,fh.2 j])

theorem rounded_step {s : Shift} {lo hi : Vector} (fl : Fits (shiftValue s) lo)
    (fh : Fits (shiftValue s) hi) (k : Fin 512) (x y : Origin)
    (hx : Rounded s (blend lo hi (k.castAdd 1)) x.common)
    (hy : Rounded s (blend lo hi k.succ) y.common) : distance y.shared x.shared ≤ 1 := by
  let b := blend lo hi (k.castAdd 1)
  let c := blend lo hi k.succ
  have nearX : distance b x.shared ≤ ∑ j, coordError j := by
    rw [distance_comm]
    exact rounded_distance hx
  have nearY : distance y.shared c ≤ ∑ j, coordError j := rounded_distance hy
  have diff : distance c b ≤ ∑ j, (2*limit j)/512 := blend_step fl fh k
  have maxStep : (∑ j, coordError j)+(∑ j, (2*limit j)/512)+(∑ j, coordError j) ≤ 1 := by
    decide +kernel
  have h1 := distance_triangle y.shared c x.shared
  have h2 := distance_triangle c b x.shared
  linarith

end CalibrationInformation.Normal.Lower
