module

public import KVReads.Li.Index.Basic

/-!
# Rational score widths and separation

The denominator estimate is uniform over the order in which the 128
products are added. This also bounds an intermediate partial sum, before
a cancellation in the complete dot product.
-/

@[expose] public section

namespace KVReads.Li.Index

variable {b : ℕ} {q k q' k' : Fin 128 → ℚ}

theorem Fits.abs_le (hq : Fits b q) (j : Fin 128) : |q j| ≤ (2:ℚ)^b := by
  have hd : (1:ℚ) ≤ (q j).den := by exact_mod_cast (q j).den_pos
  have hn : |(q j).num| ≤ (2:ℤ)^b := by
    rw [← Int.natCast_natAbs]
    exact_mod_cast (hq j).1
  rw [← (q j).num_div_den, abs_div, abs_of_nonneg (by positivity : 0 ≤ ((q j).den : ℚ))]
  exact (div_le_self (abs_nonneg _) hd).trans (by exact_mod_cast hn)

private theorem numerator {x : ℚ} {a d : ℕ} (hx : |x| ≤ (2:ℚ)^a)
    (hd : x.den ≤ 2^d) : x.num.natAbs ≤ 2^(a+d) := by
  have h : (x.num:ℚ) = x * x.den :=
    (div_eq_iff (Nat.cast_ne_zero.mpr x.den_ne_zero)).mp x.num_div_den
  have hu : |(x.num:ℚ)| ≤ 2^(a+d) := by
    rw [h, abs_mul, abs_of_nonneg (by positivity : 0 ≤ (x.den:ℚ)), pow_add]
    exact mul_le_mul hx (by exact_mod_cast hd) (by positivity) (by positivity)
  have h' : |x.num| ≤ (2:ℤ)^(a+d) := by exact_mod_cast hu
  rw [← Int.natCast_natAbs] at h'
  exact_mod_cast h'

private theorem product_den (hq : Fits b q) (hk : Fits b k) (j : Fin 128) :
    (q j * k j).den ≤ 2^(2*b) := by
  rw [two_mul, pow_add]
  exact (Nat.le_of_dvd (Nat.mul_pos (q j).den_pos (k j).den_pos)
    (Rat.mul_den_dvd _ _)).trans (Nat.mul_le_mul (hq j).2 (hk j).2)

private theorem partial_den (hq : Fits b q) (hk : Fits b k) (s : Finset (Fin 128)) :
    (∑ j ∈ s, q j * k j).den ≤ 2^(2*b*s.card) := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert j s hj ih =>
    rw [Finset.sum_insert hj, Finset.card_insert_of_notMem hj, Nat.mul_succ, Nat.add_comm (2*b*s.card), pow_add]
    exact (Nat.le_of_dvd (Nat.mul_pos (q j * k j).den_pos (Rat.den_pos _))
      (Rat.add_den_dvd _ _)).trans (Nat.mul_le_mul (product_den hq hk j) ih)

private theorem partial_abs (hq : Fits b q) (hk : Fits b k) (s : Finset (Fin 128)) :
    |∑ j ∈ s, q j * k j| ≤ (2:ℚ)^(2*b+7) := by
  have hc : s.card ≤ 128 := by simpa only [Fintype.card_fin] using s.card_le_univ
  calc
    _ ≤ ∑ j ∈ s, |q j * k j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _j ∈ s, (2:ℚ)^b * 2^b := Finset.sum_le_sum fun j _ => by
      rw [abs_mul]
      exact mul_le_mul (hq.abs_le j) (hk.abs_le j) (abs_nonneg _) (by positivity)
    _ = (s.card:ℚ) * (2^b * 2^b) := by rw [Finset.sum_const, nsmul_eq_mul]
    _ ≤ 128 * (2^b * 2^b) :=
      mul_le_mul_of_nonneg_right (by exact_mod_cast hc) (by positivity)
    _ = _ := by rw [two_mul, pow_add, pow_add]; ring

theorem partial_bounds (hq : Fits b q) (hk : Fits b k) (s : Finset (Fin 128)) :
    (∑ j ∈ s, q j * k j).num.natAbs ≤ 2^(258*b+7) ∧
      (∑ j ∈ s, q j * k j).den ≤ 2^(256*b) := by
  have hc : s.card ≤ 128 := by simpa only [Fintype.card_fin] using s.card_le_univ
  have hd := (partial_den hq hk s).trans (Nat.pow_le_pow_right
    (by decide) (show 2*b*s.card ≤ 256*b by nlinarith))
  exact ⟨by simpa only [show 2*b+7+256*b = 258*b+7 by omega] using
    numerator (partial_abs hq hk s) hd, hd⟩

theorem dot_bounds (hq : Fits b q) (hk : Fits b k) :
    (dot q k).num.natAbs ≤ 2^(258*b+7) ∧ (dot q k).den ≤ 2^(256*b) :=
  partial_bounds hq hk Finset.univ

theorem sub_dot_bounds (hq : Fits b q) (hk : Fits b k)
    (hq' : Fits b q') (hk' : Fits b k') :
    (dot q k - dot q' k').num.natAbs ≤ 2^(514*b+8) ∧
      (dot q k - dot q' k').den ≤ 2^(512*b) := by
  have hd : (dot q k - dot q' k').den ≤ 2^(512*b) := by
    rw [show 512*b = 256*b + 256*b by omega, pow_add]
    exact (Nat.le_of_dvd (Nat.mul_pos (dot q k).den_pos (dot q' k').den_pos)
      (Rat.sub_den_dvd _ _)).trans
      (Nat.mul_le_mul (dot_bounds hq hk).2 (dot_bounds hq' hk').2)
  have ha : |dot q k - dot q' k'| ≤ (2:ℚ)^(2*b+8) := by
    calc
      _ ≤ |dot q k| + |dot q' k'| := abs_sub _ _
      _ ≤ (2:ℚ)^(2*b+7) + 2^(2*b+7) :=
        add_le_add (partial_abs hq hk _) (partial_abs hq' hk' _)
      _ = _ := by rw [show 2*b+8 = (2*b+7)+1 by omega, pow_succ]; ring
  exact ⟨by simpa only [show 2*b+8+512*b = 514*b+8 by omega] using numerator ha hd, hd⟩

theorem dot_gap (hq : Fits b q) (hk : Fits b k) (hk' : Fits b k')
    (lt : dot q k < dot q k') : 1 / (2:ℚ)^(512*b) ≤ dot q k' - dot q k := by
  let x := dot q k' - dot q k
  have hx : 0 < x := sub_pos.mpr lt
  have hd : (x.den:ℚ) ≤ 2^(512*b) := by exact_mod_cast (sub_dot_bounds hq hk' hq hk).2
  have hn : (1:ℚ) ≤ x.num := by exact_mod_cast Rat.num_pos.mpr hx
  calc
    _ ≤ 1 / (x.den:ℚ) := one_div_le_one_div_of_le (by positivity) hd
    _ ≤ (x.num:ℚ) / x.den := div_le_div_of_nonneg_right hn (by positivity)
    _ = _ := x.num_div_den

end KVReads.Li.Index
