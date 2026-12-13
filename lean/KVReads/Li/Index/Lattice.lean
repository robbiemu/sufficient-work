module

public import KVReads.Li.Index.Rational

/-!
# Reducing a strict comparison to one on integer dots

Only the key is rounded. The query clears its own denominators, without
a common denominator across the population. All choices of scale depend
on the declared width and block capacity, never on a future query.
-/

@[expose] public section

namespace KVReads.Li.Index

variable {b : ℕ} {q k k' : Fin 128 → ℚ}

def grid (b : ℕ) : ℕ := 2^(513*b+10)

def rounded (b : ℕ) (k : Fin 128 → ℚ) (j : Fin 128) : ℤ :=
  ⌊(grid b:ℚ) * k j⌋

def denominator (q : Fin 128 → ℚ) := ∏ j, (q j).den

def cleared (q : Fin 128 → ℚ) : Fin 128 → ℤ :=
  let d := denominator q
  fun j => (q j).num * (d / (q j).den : ℕ)

theorem denominator_pos (q : Fin 128 → ℚ) : 0 < denominator q :=
  Finset.prod_pos fun j _ => (q j).den_pos

theorem denominator_le (hq : Fits b q) : denominator q ≤ 2^(128*b) := by
  calc
    _ ≤ ∏ _j : Fin 128, (2:ℕ)^b := Finset.prod_le_prod fun j _ => (hq j).2
    _ = _ := by rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← pow_mul, mul_comm b]

theorem cleared_eq (q : Fin 128 → ℚ) (j : Fin 128) :
    (cleared q j:ℚ) = denominator q * q j := by
  have h : denominator q / (q j).den * (q j).den = denominator q :=
    Nat.div_mul_cancel (Finset.dvd_prod_of_mem (fun i => (q i).den) (Finset.mem_univ j))
  have h' : ((denominator q / (q j).den : ℕ) : ℚ) * (q j).den = denominator q := by
    exact_mod_cast h
  have hn : ((q j).num:ℚ) = q j * (q j).den :=
    (div_eq_iff (Nat.cast_ne_zero.mpr (q j).den_ne_zero)).mp (q j).num_div_den
  simp only [cleared, Int.cast_mul, Int.cast_natCast, hn]
  calc
    _ = ((denominator q / (q j).den : ℕ) : ℚ) * (q j).den * q j := by ring
    _ = _ := by rw [h']

theorem cleared_bound (hq : Fits b q) (j : Fin 128) :
    (cleared q j).natAbs ≤ 2^(129*b) := by
  simp only [cleared, Int.natAbs_mul, Int.natAbs_natCast]
  rw [show 129*b = b + 128*b by omega, pow_add]
  exact Nat.mul_le_mul (hq j).1 ((Nat.div_le_self _ _).trans (denominator_le hq))

theorem grid_pos (b : ℕ) : 0 < grid b := by unfold grid; positivity

theorem rounded_bound (hk : Fits b k) (j : Fin 128) :
    (rounded b k j).natAbs ≤ 2^(514*b+10) + 1 := by
  have h : |(grid b:ℚ) * k j| ≤ 2^(514*b+10) := by
    rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg _)]
    refine (mul_le_mul_of_nonneg_left (hk.abs_le j) (Nat.cast_nonneg (grid b))).trans_eq ?_
    rw [grid, Nat.cast_pow, Nat.cast_ofNat, ← pow_add, show 513*b+10+b = 514*b+10 by omega]
  have hp := abs_le.mp h
  have h' : |(rounded b k j:ℚ)| ≤ 2^(514*b+10) + 1 := by
    unfold rounded
    exact abs_le.mpr ⟨by linarith [Int.lt_floor_add_one ((grid b:ℚ)*k j)],
      by linarith [Int.floor_le ((grid b:ℚ)*k j)]⟩
  have hz : |rounded b k j| ≤ (2:ℤ)^(514*b+10) + 1 := by exact_mod_cast h'
  rw [← Int.natCast_natAbs] at hz
  exact_mod_cast hz

theorem coordinate_error (b : ℕ) (k : Fin 128 → ℚ) (j : Fin 128) :
    |k j - (rounded b k j:ℚ) / grid b| ≤ 1 / (grid b:ℚ) := by
  have hg : (0:ℚ) < grid b := by exact_mod_cast grid_pos b
  rw [sub_div' hg.ne', abs_div, abs_of_pos hg]
  apply div_le_div_of_nonneg_right _ hg.le
  rw [mul_comm (k j), rounded, abs_of_nonneg (sub_nonneg.mpr (Int.floor_le _))]
  linarith [Int.lt_floor_add_one ((grid b:ℚ)*k j)]

theorem score_identity (b : ℕ) (q k : Fin 128 → ℚ) :
    (Halfspace.dot (cleared q) (rounded b k):ℚ) / (denominator q * (grid b:ℚ)) =
      ∑ j, q j * ((rounded b k j:ℚ) / grid b) := by
  have hd : (0:ℚ) < denominator q := by exact_mod_cast denominator_pos q
  rw [Halfspace.dot, Int.cast_sum, Finset.sum_div]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Int.cast_mul, cleared_eq, mul_assoc, mul_div_mul_left _ _ hd.ne', mul_div_assoc]

theorem score_error (hq : Fits b q) (k : Fin 128 → ℚ) :
    |dot q k - (Halfspace.dot (cleared q) (rounded b k):ℚ) / (denominator q * (grid b:ℚ))|
      ≤ 128 * (2:ℚ)^b / grid b := by
  rw [score_identity, dot, ← Finset.sum_sub_distrib]
  calc
    _ ≤ ∑ j, |q j * k j - q j * ((rounded b k j:ℚ) / grid b)| :=
      Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _j : Fin 128, (2:ℚ)^b * (1 / grid b) := Finset.sum_le_sum fun j _ => by
      rw [← mul_sub, abs_mul]
      exact mul_le_mul (hq.abs_le j) (coordinate_error _ _ _) (abs_nonneg _) (by positivity)
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num; ring

theorem error_lt_quarter (b : ℕ) :
    128 * (2:ℚ)^b / grid b < (1 / (2:ℚ)^(512*b)) / 4 := by
  rw [grid, Nat.cast_pow, Nat.cast_ofNat, show 513*b+10 = 512*b+b+10 by omega,
    pow_add _ (512*b+b), pow_add _ (512*b)]
  field_simp
  norm_num

theorem rounded_strict (hq : Fits b q) (hk : Fits b k) (hk' : Fits b k')
    (lt : dot q k < dot q k') :
    Halfspace.dot (cleared q) (rounded b k) < Halfspace.dot (cleared q) (rounded b k') := by
  have hp : 0 < (denominator q:ℚ) * grid b :=
    mul_pos (by exact_mod_cast denominator_pos q) (by exact_mod_cast grid_pos b)
  have h : (Halfspace.dot (cleared q) (rounded b k):ℚ) / (denominator q * (grid b:ℚ)) <
      (Halfspace.dot (cleared q) (rounded b k'):ℚ) / (denominator q * (grid b:ℚ)) := by
    have h₁ := (abs_sub_le_iff.mp (score_error hq k)).2
    have h₂ := (abs_sub_le_iff.mp (score_error hq k')).1
    linarith only [h₁, h₂, lt, error_lt_quarter b, dot_gap hq hk hk' lt]
  exact_mod_cast (div_lt_div_iff_of_pos_right hp).mp h

end KVReads.Li.Index
